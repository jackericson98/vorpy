import os
import sys
import csv
import json
from hashlib import sha256
from vorpy.src.network.runtime_diagnostics import checkpoint, verbose_build
import time
import numpy as np
import pandas as pd
from time import perf_counter as now
from numpy import array, inf, cbrt, sqrt
from vorpy.src.calculations import get_time
from vorpy.src.calculations import calc_length
from vorpy.src.calculations import global_vars
from vorpy.src.network.analyze import (
    analyze,
    analyze_geometry_only,
    diagnose_geometry_completeness,
)
from vorpy.src.network.build_net import build
from vorpy.src.network.build_edge1 import build_edge
from vorpy.src.network.build_surfs import build_surfs
from vorpy.src.network.perimeter import canonicalize_edge_orientation, stable_vertex_identity
from vorpy.src.network.mark_doublets import mark_doublets
from vorpy.src.network.find_net_verts import find_net_verts
from vorpy.src.network.net_logs_connect import net_logs_connect
from vorpy.src.network.edge_geometry_diagnostics import diagnose_aw_edge_geometry
from vorpy.src.boundary import (
    normalize_cell_target,
    normalize_retained_system_indices,
    normalize_solvent_mode,
)
from vorpy.src.geometry.periodic_box import scaled_vertex_region


def _progress_label(value):
    """Return a stable progress label without object memory addresses."""
    if isinstance(value, str):
        return value
    if value is None:
        return ""
    for attribute in ("progress_label", "group_name", "name"):
        label = getattr(value, attribute, None)
        if isinstance(label, str) and label.strip():
            return label
    return type(value).__name__


def _build_timing_enabled(net):
    """Return whether opt-in Network.build timing is enabled."""
    settings = getattr(net, 'settings', None) or {}
    env_value = os.environ.get('VORPY_TIMING', '').strip().lower()
    return bool(
        settings.get('timing', False)
        or settings.get('verbose', False)
        or env_value in {'1', 'true', 'yes', 'on'}
    )


def _aw_provenance_enabled(net):
    settings = getattr(net, 'settings', None) or {}
    env_value = os.environ.get('VORPY_AW_PROVENANCE', '').strip().lower()
    return bool(
        settings.get('aw_provenance', False)
        or env_value in {'1', 'true', 'yes', 'on'}
    )


def _timing_sum(values, keys):
    return sum(float(values.get(key, 0.0)) for key in keys)


def _build_timing_payload(net, stages, total_seconds):
    """Build the stable, JSON-safe timing record emitted by Network.build."""
    surface = getattr(net, 'surface_timing', {}) or {}
    surface_detail = getattr(net, 'build_surf_timing', {}) or {}
    analysis = getattr(net, 'analysis_timing', {}) or {}

    geometric_predicates = _timing_sum(
        surface_detail,
        (
            'com_contains_setup', 'com_contains_query',
            'tri_shapely_setup', 'tri_point_filter', 'tri_sort', 'tri_reassign',
        ),
    )
    surface_curvature = _timing_sum(
        surface_detail,
        ('combined_curvature', 'mean_curvature', 'gauss_curvature', 'flat_curvature_init'),
    )
    surface_build_total = float(surface_detail.get('total', 0.0))
    surface_mesh_generation = max(
        surface_build_total - geometric_predicates - surface_curvature,
        0.0,
    )

    def row_count(value):
        try:
            return len(value)
        except (AttributeError, TypeError):
            return 0

    balls = getattr(net, 'balls', None)
    complete = balls['complete'] if balls is not None and 'complete' in balls else ()
    counts = {
        'balls': row_count(balls),
        'vertices': row_count(getattr(net, 'verts', None)),
        'edges': row_count(getattr(net, 'edges', None)),
        'surfaces': row_count(getattr(net, 'surfs', None)),
        'complete_cells': sum(bool(value) for value in complete),
    }
    counts.update(getattr(net, 'surface_counts', {}) or {})
    stage_total = sum(stages.values())
    return {
        'schema_version': 1,
        'unit': 'seconds',
        'total_seconds': float(total_seconds),
        'unattributed_seconds': max(float(total_seconds) - stage_total, 0.0),
        'stages': {key: float(value) for key, value in stages.items()},
        # These are child buckets from the existing surface/analysis timers;
        # they are diagnostic detail and must not be added to ``stages``.
        'breakdown_seconds': {
            'geometric_predicates': geometric_predicates,
            'surface_mesh_generation': surface_mesh_generation,
            'surface_curvature': surface_curvature,
            'intermediate_conversions': _timing_sum(
                surface,
                ('lookup', 'storage', 'dataframe_assignment'),
            ),
            'completeness_analysis': float(analysis.get('completeness', 0.0)),
        },
        'counts': counts,
    }


def _emit_build_timing(net, stages, total_seconds):
    payload = _build_timing_payload(net, stages, total_seconds)
    net.build_timing = payload
    print('VORPY_BUILD_TIMING ' + json.dumps(
        payload, sort_keys=True, separators=(',', ':'), allow_nan=False,
    ))


class Network:
    """
    A class representing a network of balls, vertices, edges, and surfaces.
    This class handles the construction and analysis of a network structure, including:
    - Ball sorting and organization
    - Vertex finding and connection
    - Edge building
    - Surface construction
    - Network analysis
    """

    def __init__(self, locs, rads, names=None, group=None, iface_grps=None, group_name=None, settings=None, balls=None,
                 verts=None, edges=None, surfs=None, box=None, sort_balls=False, build_net=False,
                 masses=None, system=None, source_network_id=None,
                 generator_system_indices=None, generator_stable_ids=None,
                 solvent_local_indices=None, solvent_generator_ids=None,
                 solvent_mode=None, retained_system_indices=None,
                 retained_generator_ids=None, cell_target=None):
        """
        Initialize a Network object with the given parameters.

        Args:
            locs: List of ball locations
            rads: List of ball radii
            names: Optional list of ball names
            group: Optional group of loc and rad indices for calculation
            settings: Optional settings dictionary
            balls: Optional DataFrame of balls
            verts: Optional DataFrame of vertices
            edges: Optional DataFrame of edges
            surfs: Optional DataFrame of surfaces
            box: Optional box dictionary
            sort_balls: Whether to sort balls on initialization
            build_net: Whether to build network on initialization
            masses: Optional list of ball masses
            system: Optional System object
            source_network_id: Optional explicit producer/archive namespace
                propagated to immutable NetworkView selections
            generator_system_indices: System-global ID for each local generator;
                ``None`` marks appended numerical boundary generators.
            generator_stable_ids: Deterministic producer IDs for generators.
            solvent_local_indices: Local generator indices classified as solvent.
            solvent_generator_ids: Stable IDs for participating solvent generators.
            solvent_mode: Explicit solvent-generator universe mode.
            retained_system_indices: Explicit System-global molecular rows retained
                from the otherwise excluded solvent/ion universe.
            retained_generator_ids: Stable IDs corresponding to retained rows.
        """
        # Main network defining objects
        self.group = group  # Group          : List of loc and rad indices for calculation
        self.iface_grps = iface_grps  # Interface Grps : Tuple of lists of ball indices from groups in an interface
        self.group_name = group_name  # Group Name     : Name of the group that the network comes from

        # Optional presentation context for subordinate networks (for example,
        # buried-water networks solved as part of an Interface). Defaults keep
        # legacy behavior for ordinary System/Group networks.
        self.progress_network_name = (
            settings.get('_progress_network_name')
            if isinstance(settings, dict) else None
        )
        self.progress_process_prefix = None
        self.completion_kind = (
            settings.get('_completion_kind', 'network')
            if isinstance(settings, dict) else 'network'
        )
        self.settings = settings  # Settings       : surf_res, surf_col, surf_schm, max_vert, net_type
        self.metrics = {'start': now()}  # Metrics        : Holds the time measurements for the build
        self.progress_window = None  # Prog. Window   : Progress window for GUI updates
        self._progress_line_len = 0
        self.loaded_from_logs = False  # Logs Flag      : Determines how the net was created

        # Network element lists
        self.balls = balls  # Balls          : Ball DF    - (loc, rad, verts, edges, surfs, vol)
        self.verts = verts  # Vertices       : Vertex DF  - (loc, rad, balls, edges, surfs)
        self.edges = edges  # Edges          : Edge DF    - (center, points, balls, verts, surfs, length)
        self.surfs = surfs  # Surfaces       : Surface DF - (center, points, tris, balls, verts, edges, sa)

        # Tool for splitting up the balls
        self.box = box  # Box           : Dictionary: Ball box, sub_boxes, and

        # System element
        self.sys = system
        self.source_network_id = source_network_id
        self.generator_system_indices = (
            None if generator_system_indices is None
            else tuple(generator_system_indices)
        )
        self.generator_stable_ids = (
            None if generator_stable_ids is None
            else tuple(str(value) for value in generator_stable_ids)
        )
        self.solvent_local_indices = tuple(solvent_local_indices or ())
        self.solvent_generator_ids = tuple(str(value) for value in (solvent_generator_ids or ()))
        self.solvent_mode = solvent_mode
        configured_cell_target = cell_target
        if configured_cell_target is None and isinstance(settings, dict):
            configured_cell_target = settings.get('cell_target')
        self.cell_target = normalize_cell_target(configured_cell_target).value
        self.solvent_cells_complete = None
        self.solvent_generator_digest = None
        self.retained_system_indices = normalize_retained_system_indices(
            retained_system_indices
        )
        self.retained_generator_ids = tuple(
            str(value) for value in (retained_generator_ids or ())
        )
        self.retained_generator_digest = None
        self.boundary_indices = ()
        self.boundary_generators = ()
        self.boundary_config = None
        self.boundary_mode = None

        if iface_grps is not None:
            if len(iface_grps) != 2:
                raise ValueError(
                    "Interface networks require exactly two interface groups."
                )

            self.iface_grps = tuple(
                set(group_indices)
                for group_indices in iface_grps
            )

            overlap = self.iface_grps[0].intersection(self.iface_grps[1])

            if overlap:
                raise ValueError(
                    f"Interface groups overlap by {len(overlap)} balls: "
                    f"{sorted(overlap)}"
                )

        self.network_mode = (
            "interface"
            if self.iface_grps is not None
            else "complete"
        )

        # Set up the balls
        if names is None:
            names = [str(i) for i in range(len(locs))]
        if self.balls is None:
            self.balls = pd.DataFrame({'loc': locs, 'rad': rads, 'num': [i for i in range(len(locs))], 'name': names,
                                       'mass': masses})
        if self.generator_system_indices is not None:
            if len(self.generator_system_indices) != len(self.balls):
                raise ValueError("generator_system_indices must match the Network balls")
            self.balls["system_num"] = pd.Series(
                [
                    -1 if value is None else int(value)
                    for value in self.generator_system_indices
                ],
                index=self.balls.index,
                dtype=int,
            )
            self.boundary_indices = tuple(
                index for index, value in enumerate(self.generator_system_indices)
                if value is None
            )
        if self.generator_stable_ids is not None:
            if len(self.generator_stable_ids) != len(self.balls):
                raise ValueError("generator_stable_ids must match the Network balls")
            self.balls["stable_id"] = list(self.generator_stable_ids)
        if self.solvent_local_indices:
            solvent_flags = [
                index in set(self.solvent_local_indices)
                for index in range(len(self.balls))
            ]
            self.balls["is_solvent_generator"] = solvent_flags
        elif "is_solvent_generator" not in self.balls:
            self.balls["is_solvent_generator"] = False
        if "is_boundary_generator" not in self.balls:
            boundary_indices = set(self.boundary_indices)
            self.balls["is_boundary_generator"] = [
                index in boundary_indices
                for index in range(len(self.balls))
            ]
        self.refresh_solvent_provenance()
        # Sort the balls if need be
        if sort_balls:
            self.sort_balls()
        # If the user wants to build the net
        if build_net:
            if self.settings is None:
                self.default_settings()

    def refresh_solvent_provenance(self):
        """Refresh producer-attested solvent mode and membership evidence."""
        settings_mode = (
            self.settings.get("solvent_mode")
            if isinstance(self.settings, dict) else None
        )
        mode_value = self.solvent_mode if self.solvent_mode is not None else settings_mode
        if mode_value is None:
            return None
        mode = normalize_solvent_mode(mode_value)
        self.solvent_mode = mode.value

        if self.generator_system_indices is None and "system_num" in self.balls:
            self.generator_system_indices = tuple(
                None if pd.isna(value) else int(value)
                for value in self.balls["system_num"]
            )
        if self.generator_stable_ids is None and "stable_id" in self.balls:
            self.generator_stable_ids = tuple(
                str(value) for value in self.balls["stable_id"]
            )
        if not self.solvent_local_indices and "is_solvent_generator" in self.balls:
            self.solvent_local_indices = tuple(
                index for index, value in enumerate(self.balls["is_solvent_generator"])
                if bool(value)
            )

        if not self.solvent_generator_ids:
            stable_ids = self.generator_stable_ids or tuple(
                f"system:{value}" if value is not None else f"boundary:{index}"
                for index, value in enumerate(self.generator_system_indices or ())
            )
            self.solvent_generator_ids = tuple(
                stable_ids[index] for index in self.solvent_local_indices
            )
        if self.solvent_generator_ids:
            payload = json.dumps(
                list(self.solvent_generator_ids), separators=(",", ":"), ensure_ascii=True
            ).encode("utf-8")
            self.solvent_generator_digest = sha256(payload).hexdigest()
        elif mode.value == "FULL_SOLVENT":
            # FULL_SOLVENT is also a valid explicit policy for a structure
            # containing no solvent.  Preserve an attested empty participant
            # set so typed Results can distinguish this policy from an
            # unrecorded/legacy solvent universe.
            self.solvent_generator_digest = sha256(b"[]").hexdigest()
        else:
            self.solvent_generator_digest = None

        if self.retained_system_indices or self.retained_generator_ids:
            payload = json.dumps(
                {
                    "system_indices": tuple(self.retained_system_indices),
                    "generator_ids": tuple(self.retained_generator_ids),
                },
                separators=(",", ":"),
                ensure_ascii=True,
                sort_keys=True,
            ).encode("utf-8")
            self.retained_generator_digest = sha256(payload).hexdigest()
        else:
            self.retained_generator_digest = None

        group_indices = set(self.group or ())
        self.solvent_cells_complete = bool(
            mode.value == "FULL_SOLVENT"
            and set(self.solvent_local_indices).issubset(group_indices)
        )
        if isinstance(self.settings, dict):
            self.settings["solvent_mode"] = mode.value
            self.settings["cell_target"] = self.cell_target
            self.settings["solvent_generator_digest"] = self.solvent_generator_digest
            self.settings["solvent_cells_complete"] = self.solvent_cells_complete
        return self.solvent_provenance

    @property
    def solvent_provenance(self):
        if self.solvent_mode is None:
            return None
        provenance = {
            "solvent_mode": self.solvent_mode,
            "solvent_generator_digest": self.solvent_generator_digest,
            "solvent_cells_complete": self.solvent_cells_complete,
            "solvent_local_indices": tuple(self.solvent_local_indices),
            "solvent_generator_ids": tuple(self.solvent_generator_ids),
            "generator_membership": self.generator_membership_evidence,
        }
        resolution = (
            self.settings.get("solvent_mode_resolution")
            if isinstance(self.settings, dict) else None
        )
        if resolution is not None:
            provenance["solvent_mode_resolution"] = resolution
        return provenance

    @property
    def retained_generator_provenance(self):
        """Return explicit molecular-component retention evidence."""
        return {
            "policy": "explicit_system_indices",
            "retained_system_indices": tuple(self.retained_system_indices),
            "retained_generator_ids": tuple(self.retained_generator_ids),
            "retained_generator_digest": self.retained_generator_digest,
            "boundary_independent": True,
        }

    @property
    def participating_solvent_generator_digest(self):
        """Compatibility alias for older FORGE diagnostics."""
        return self.solvent_generator_digest

    @property
    def generator_membership_evidence(self):
        """Immutable local-to-system membership and boundary evidence."""
        system_indices = self.generator_system_indices or ()
        stable_ids = self.generator_stable_ids or ()
        solvent_indices = set(self.solvent_local_indices)
        boundary_indices = set(self.boundary_indices)
        return tuple(
            (
                int(local_index),
                None if local_index >= len(system_indices) else system_indices[local_index],
                None if local_index >= len(stable_ids) else stable_ids[local_index],
                local_index in solvent_indices,
                local_index in boundary_indices,
            )
            for local_index in range(len(self.balls))
        )

    def default_settings(self, surf_res=0.2, box_size=1.5, max_vert=40, build_type='all', net=None,
                         net_type='aw', surf_col='rainbow', surf_scheme='int_mean_curv', num_splits=None, print_metrics=False,
                         scheme_factor='log', make_net=False, verts=None):
        """
        Set default settings for the network.

        Args:
            surf_res: Surface resolution
            box_size: Box size multiplier
            max_vert: Maximum vertex size
            build_type: Type of build
            net: Network type
            net_type: Network construction type
            surf_col: Surface color scheme
            surf_scheme: Surface scheme
            num_splits: Number of box splits
            print_metrics: Whether to print metrics
            scheme_factor: Scheme factor
            make_net: Whether to make network
            verts: Optional vertices
        """
        self.settings = {'surf_res': surf_res, 'surf_col': surf_col, 'surf_scheme': surf_scheme, 'max_vert': max_vert,
                         'box_size': box_size, 'net_type': net_type, 'build_type': build_type, 'num_splits': num_splits,
                         'print_metrics': print_metrics, 'atom_rad': None, 'scheme_factor': scheme_factor,
                         'foam_box': None, 'sys_dir': os.getcwd()}

    def get_solve_context_key(self, *, frame_id=None, environment=None,
                              partition_scheme=None, solver_version=None,
                              build_options=None):
        """Return the deterministic identity for this network's solve inputs.

        This is metadata only.  It never builds, reuses, or mutates network
        geometry.  The optional arguments are forwarded to the identity
        builder so callers can make frame/environment provenance explicit.
        """
        from vorpy.src.network.aw_geometry_reuse import (
            DEFAULT_SOLVER_VERSION,
            build_solve_context_key,
        )

        return build_solve_context_key(
            self,
            frame_id=frame_id,
            environment=environment,
            partition_scheme=partition_scheme,
            build_options=build_options,
            solver_version=(
                DEFAULT_SOLVER_VERSION
                if solver_version is None else solver_version
            ),
        )

    def make_view(self, *, group_ids=None, iface_grps=None,
                  source_network_id=None):
        """Return a read-only selection over this solved network.

        ``group_ids`` and ``iface_grps`` are explicit system-global generator
        IDs.  View creation only reads existing topology and never invokes a
        network build or mutates this Network.
        """
        from vorpy.src.network.views import NetworkView, NetworkViewError

        if group_ids is not None and iface_grps is not None:
            raise NetworkViewError("Choose either group_ids or iface_grps, not both.")
        if group_ids is not None:
            return NetworkView.for_group(
                self,
                group_ids,
                source_network_id=source_network_id,
            )
        if iface_grps is not None:
            if len(iface_grps) != 2:
                raise NetworkViewError("Interface views require exactly two groups.")
            return NetworkView.for_interface(
                self,
                iface_grps[0],
                iface_grps[1],
                source_network_id=source_network_id,
            )
        raise NetworkViewError("A group or ordered interface selection is required.")

    def calc_box(self, locs, rads, return_val=False, box_size=None):
        """
        Calculate the dimensions of a box x times the size of the balls.

        Args:
            locs: List of ball locations
            rads: List of ball radii
            return_val: Whether to return the box value
            box_size: Optional box size multiplier

        Returns:
            If return_val is True, returns the box vertices
        """
        # Set up the minimum and maximum x, y, z coordinates
        min_vert = array([inf, inf, inf])
        max_vert = array([-inf, -inf, -inf])
        if box_size is None:
            box_size = self.settings['box_size']
        region = self.settings.get('vertex_region') if isinstance(self.settings, dict) else None
        grid_box_size = max(1.25, box_size) if region else box_size
        # Loop through each ball in the network
        for loc in locs:
            # Loop through x, y, z
            for i in range(3):
                # If x, y, z values are less replace the value in the mins list
                if loc[i] < min_vert[i]:
                    min_vert[i] = loc[i]
                # If x, y, z values are greater replace the value in the maxes list
                if loc[i] > max_vert[i]:
                    max_vert[i] = loc[i]
        # Get the vector between the minimum and maximum vertices for the defining box
        r_box = max_vert - min_vert
        # If the balls are in the same plane adjust the balls
        for i in range(3):
            if r_box[i] == 0 or abs(r_box[i]) == inf:
                r_box[i], min_vert[i], max_vert[i] = 4 * rads[0], locs[0][i], locs[0][i]
        # Set the new vertices to the x factor times the vector between them added to their complimentary vertices
        min_vert, max_vert = (
            max_vert - r_box * grid_box_size,
            min_vert + r_box * grid_box_size,
        )
        # Return the list of array turned list vertices
        box = [[round(_, 3) for _ in min_vert], [round(_, 3) for _ in max_vert]]
        # If the values are to be returned
        if return_val:
            return box
        if self.box is None:
            self.box = {}
        self.box['verts'] = box
        if region:
            self.box['vertex_region'] = scaled_vertex_region(region, box_size)
        else:
            self.box.pop('vertex_region', None)
        return box

    def update_progress(self, process, progress=0.0):
        """Report this network's current process to the parent System."""
        progress = max(0.0, min(float(progress), 100.0))

        progress_process = _progress_label(process)
        if self.progress_process_prefix:
            progress_process = f"{self.progress_process_prefix} - {progress_process}"

        progress_network = _progress_label(
            self.progress_network_name or self.group_name
        )

        parent = getattr(self, 'sys', None)
        if parent is not None:
            if getattr(parent, 'frame_count', 0) > 1:
                progress_network = (f'{progress_network} - Frame {parent.frame_index}'
                                    f'/{parent.frame_count}')
            parent.update_progress(
                process=progress_process,
                progress=progress,
                network=progress_network,
            )
            return

        # Fallback for standalone Network use
        verbose = bool(
            getattr(self, 'verbose', False)
            or (isinstance(self.settings, dict) and self.settings.get('verbose', False))
        )
        if not verbose and not getattr(sys.stdout, 'isatty', lambda: False)():
            self._progress_line_len = 0
            return
        my_time = now() - self.metrics['start']
        h, m, s = get_time(my_time)
        message = (
            f"{int(h)}:{int(m):02d}:{s:05.2f} - "
            f'{progress_network} - {progress_process} - {progress:.2f} %'
        )
        interactive = getattr(sys.stdout, 'isatty', lambda: False)()
        if not interactive:
            process_changed = progress_process != getattr(
                self, '_progress_last_process', None
            )
            self._progress_last_process = progress_process
            self._progress_line_len = 0
            if not verbose or (not process_changed and progress < 100.0):
                return
            print(message, flush=True)
            return
        padding = " " * max(
            0, getattr(self, '_progress_line_len', 0) - len(message)
        )
        print(
            f"\r{message}{padding}",
            end="",
            flush=True,
        )
        self._progress_line_len = len(message)

    def sort_balls(self, num_boxes=None):
        """
        Sort balls into their respective grid sections.

        Args:
            num_boxes: Optional number of sub-boxes to divide the network into
        """
        # Print the sorting balls prompt
        self.update_progress("Sorting balls", 0.0)
        # Check that the length of the spheres list is big enough to make a vertex
        if len(self.balls) < 4:
            return
        # Set the number of boxes to roughly 5x the number of balls must be a cube for the of cells per row/column/aisle
        elif num_boxes is None:
            n = int(0.5 * sqrt(len(self.balls))) + 1
        else:
            n = int(cbrt(num_boxes)) + 1
        self.settings['num_splits'] = n
        locs, rads = self.balls['loc'], self.balls['rad']
        # First get the box for the balls to be sorted into
        self.calc_box(locs, rads)
        # Instantiate the grid structure of lists is locations representing a grid
        self.box['sub_boxes'] = {(-1, -1, -1): [n]}
        # Get the cell size
        self.box['sub_size'] = [round((self.box['verts'][1][i] - self.box['verts'][0][i]) / n, 3) for i in range(3)]
        my_boxes = []
        # Sort the balls
        for i, loc in enumerate(locs):
            # Print the sorting balls prompt
            percentage = min((i + 1) / len(locs) * 100, 100)
            self.update_progress("Sorting balls", percentage)
            # Find the box they belong to
            box_ndxs = [int((loc[j] - self.box['verts'][0][j]) / self.box['sub_size'][j]) for j in range(3)]

            # Add the ball to the box
            try:
                self.box['sub_boxes'][box_ndxs[0], box_ndxs[1], box_ndxs[2]].append(i)
            except KeyError:
                self.box['sub_boxes'][box_ndxs[0], box_ndxs[1], box_ndxs[2]] = [i]
            # Add the box to the ball
            my_boxes.append(box_ndxs)
        # set the box data
        self.balls['box'] = my_boxes
        # Set the global variables
        global_vars(self.box['sub_boxes'], self.box['verts'], self.settings['num_splits'], max(self.balls['rad']),
                    self.box['sub_size'])
        if self.sys is not None:
            self.sys.cache_spatial_index(self)

    def find_verts(self):
        """
        Using the functions in find_vertices.py finds the vertices in the network
        """
        find_net_verts(self)

    def build_vertex_gaussian_curvature(
            self,
            tolerance=1e-7):
        """Cache cell-relative Gaussian-curvature defects at network vertices.

        Stores one dictionary per vertex in:

            self.verts['int_gauss_curv_by_ball']
        """
        if self.settings.get("net_type", "aw") != "aw":
            return

        # Local import avoids package-level circular dependencies.
        from vorpy.src.calculations.vertex_gaussian_curvature import (
            calculate_aw_network_vertex_gaussian_curvatures,
        )

        values = calculate_aw_network_vertex_gaussian_curvatures(
            self,
            tolerance=tolerance,
        )

        if len(values) != len(self.verts):
            raise ValueError(
                "Vertex Gaussian-curvature cache size does not "
                "match vertex table."
            )

        self.verts["int_gauss_curv_by_ball"] = values

    def connect(self):
        """
        Connects the network using the functions in the build_net.py file
        """
        my_lists = build(self.verts['balls'], self.verts['loc'], self.verts['dub'], len(self.balls),
                         self.metrics['start'],
                         group=self.group, interface=self.iface_grps is not None, iface_grps=self.iface_grps, net=self)
        ball_lists, vert_lists, edge_lists, surf_lists = my_lists
        self.balls['verts'], self.balls['edges'], self.balls['surfs'] = ball_lists['verts'], ball_lists['edges'], \
            ball_lists['surfs']
        self.verts['edges'], self.verts['surfs'] = vert_lists['edges'], vert_lists['surfs']
        self.edges = pd.DataFrame(edge_lists)
        self.surfs = pd.DataFrame(surf_lists)
        self.metrics['con'] = now() - self.metrics['start'] - self.metrics['vert']

    def logs_connect(self):
        """
        Connects a network loaded from logs without resolving vertices.
        """
        return net_logs_connect(self)

    def get_real_verts(self):
        my_name = os.getcwd() + '/Data/user_data/' + self.group.sys.name + '_Correct/sys/' + self.group.sys.name + \
                  '_logs.csv'
        if not os.path.exists(my_name):
            return
        with open(my_name) as csvfile:
            my_logs = csv.reader(csvfile, delimiter=',')
            at_verts = False
            vert_ndxs = []
            my_i = 0
            for i, line in enumerate(my_logs):
                if line[0] == 'Vertices':
                    at_verts = True
                    my_i = i
                    continue
                if at_verts and i > my_i + 1:
                    vert_ndxs.append([int(_) for _ in line[1:5]])
        return vert_ndxs

    def build_edges(self, compute_curvature=True):
        """Sample each edge and integrate AW curvature before building surfaces.

        Analytic edge geometry is resolved once and shared with vertex curvature.
        Both edge curvature measures use the same quadrature traversal.
        """
        from vorpy.src.calculations.edge_resolution_cache import (
            clear_aw_edge_geometry_cache, resolve_aw_edge_geometry,
            store_aw_edge_geometry_cache,
        )
        from vorpy.src.calculations.edge_curvature import calculate_aw_network_edge_curvatures

        edges_points, edges_vals, edges_lengths = [], [], []
        total_edges = len(self.edges)
        fused = (compute_curvature and self.settings['net_type'] == 'aw'
                 and self.group is not None and self.surfs is not None)
        clear_aw_edge_geometry_cache(self)
        if hasattr(self, '_aw_fused_edge_curvature_cache'):
            del self._aw_fused_edge_curvature_cache
        resolved_edges = {}
        ball_locations = self.balls['loc']
        ball_radii = self.balls['rad']
        vertex_locations = self.verts['loc']
        vertex_doublets = self.verts['dub']
        surface_lists = self.edges['surfs'] if 'surfs' in self.edges else [[]] * total_edges
        label = 'Edges + curvature' if fused else 'Edges'
        self.update_progress(f'{label}: 0 / {total_edges:,}', 0.0)

        def records():
            last_update = 0.0
            for count, (index, balls, vertices, surfaces) in enumerate(zip(
                    self.edges.index, self.edges['balls'], self.edges['verts'], surface_lists), start=1):
                vlocs = [array(vertex_locations[v]) for v in vertices]
                try:
                    points, values = build_edge(
                        locs=[array(ball_locations[b]) for b in balls],
                        rads=[ball_radii[b] for b in balls], vlocs=vlocs,
                        blocs=ball_locations, brads=ball_radii, eballs=balls,
                        res=self.settings['surf_res'],
                        straight=self.settings['net_type'] in {'prm', 'pow'},
                        edub=any(vertex_doublets[v] in {1, 2} for v in vertices),
                        edge_verts=self.verts.loc[vertices],
                    )
                except ValueError as error:
                    raise ValueError(f'Unable to build edge {index}, balls={balls}: {error}') from error
                if self.settings.get('net_type') == 'aw':
                    endpoint_keys = tuple(
                        stable_vertex_identity(self.verts.loc[int(vertex)])
                        for vertex in vertices
                    )
                    points, values, reversed_edge = canonicalize_edge_orientation(
                        points, endpoint_keys, values
                    )
                    if reversed_edge:
                        vertices = list(reversed(vertices))
                        self.edges.at[index, 'verts'] = vertices
                edges_points.append(points)
                edges_vals.append(values)
                edges_lengths.append(calc_length(array(points)))
                edge = {'balls': balls, 'verts': vertices, 'surfs': surfaces,
                        'points': points, 'vals': values}
                resolved = None
                if fused:
                    resolved = resolve_aw_edge_geometry(self, index, edge_data=edge)
                    resolved_edges[int(index)] = resolved
                current_time = time.perf_counter()
                if current_time - last_update >= 0.25 or count == total_edges:
                    self.update_progress(f'{label}: {count:,} / {total_edges:,}',
                                         100.0 * count / max(total_edges, 1))
                    last_update = current_time
                yield index, edge, resolved

        if fused:
            mean_values, gaussian_values = calculate_aw_network_edge_curvatures(
                self, edge_records=records())
            self.edges['int_mean_curv_by_ball'] = mean_values
            self.edges['int_gauss_curv_by_ball'] = gaussian_values
            curvature_cache = self._aw_fused_edge_curvature_cache
            self.edges['int_gauss_curv_by_generator'] = curvature_cache['gaussian_by_generator']
            self.edges['int_gauss_curv_by_face'] = curvature_cache['gaussian_by_face']
            store_aw_edge_geometry_cache(self, resolved_edges)
        else:
            for _ in records():
                pass
        self.edges['points'] = edges_points
        self.edges['vals'] = edges_vals
        self.edges['length'] = edges_lengths

    def build_surfaces(self, store_points=True, calculate_curvature=True):
        """
        Takes in a system and returns a fully connected network
        """
        build_surfs(
            self,
            store_points=store_points,
            calculate_curvature=calculate_curvature,
        )

    def build_edge_mean_curvature(
            self,
            quadrature_order=32,
            tolerance=1e-6):
        """Calculate and cache per-cell AW edge mean-curvature contributions.

        Stores one dictionary per edge in:

            self.edges['int_mean_curv_by_ball']

        Each dictionary maps the edge's three generating ball numbers to that
        cell's contribution to integrated mean curvature.
        """
        if self.settings.get('net_type', 'aw') != 'aw':
            return

        # Local import avoids a package-level circular dependency:
        # Network -> calculations.edge_mean_curvature
        #         -> network.edge_geometry_diagnostics
        from vorpy.src.calculations.edge_mean_curvature import (
            calculate_aw_network_edge_mean_curvatures,
        )

        values = calculate_aw_network_edge_mean_curvatures(
            self,
            quadrature_order=quadrature_order,
            tolerance=tolerance,
        )

        if len(values) != len(self.edges):
            raise ValueError(
                "Edge mean-curvature cache size does not match edge table."
            )

        self.edges['int_mean_curv_by_ball'] = values

    def build_edge_gaussian_curvature(
            self,
            quadrature_order=32,
            tolerance=1e-6):
        """Cache cell-relative edge contributions to integrated Gaussian curvature."""
        if self.settings.get("net_type", "aw") != "aw":
            return

        from vorpy.src.calculations.edge_gaussian_curvature import (
            calculate_aw_network_edge_gaussian_curvatures,
        )

        values = calculate_aw_network_edge_gaussian_curvatures(
            self,
            quadrature_order=quadrature_order,
            tolerance=tolerance,
        )

        if len(values) != len(self.edges):
            raise ValueError(
                "Edge Gaussian-curvature cache size does not match edge table."
            )

        self.edges["int_gauss_curv_by_ball"] = values
        cache = getattr(self, "_aw_fused_edge_curvature_cache", {})
        generator_values = cache.get("gaussian_by_generator") if isinstance(cache, dict) else None
        if generator_values is not None and len(generator_values) == len(self.edges):
            self.edges["int_gauss_curv_by_generator"] = generator_values
        face_values = cache.get("gaussian_by_face") if isinstance(cache, dict) else None
        if face_values is not None and len(face_values) == len(self.edges):
            self.edges["int_gauss_curv_by_face"] = face_values

    def build_surface_mean_curvature(self):
        """Cache cell-oriented smooth-surface mean-curvature contributions.

        Stores one dictionary per pairwise AW surface in:

            self.surfs['int_mean_curv_by_ball']

        The existing surface-level ``int_mean_curv`` field remains unchanged.
        """
        if self.settings.get("net_type", "aw") != "aw":
            return

        # Local import avoids package-level circular dependencies.
        from vorpy.src.calculations.surface_mean_curvature import (
            calculate_aw_network_surface_mean_curvatures,
        )

        values = calculate_aw_network_surface_mean_curvatures(self)

        if len(values) != len(self.surfs):
            raise ValueError(
                "Surface mean-curvature cache size does not match surface table."
            )

        self.surfs["int_mean_curv_by_ball"] = values

    def diagnose_aw_edges(self, tolerance=1e-6, quadrature_order=32):
        """Compare stored AW edge samples with analytic edge geometry.

        This is an opt-in, read-only diagnostic and does not alter network
        geometry, analysis fields, logs, or exports.
        """
        return diagnose_aw_edge_geometry(
            self, tolerance=tolerance, quadrature_order=quadrature_order
        )

    def diagnose_geometry_completeness(self, *, tolerance=1e-9):
        """Return read-only per-cell closure and boundedness evidence."""
        return diagnose_geometry_completeness(self, tolerance=tolerance)

    def analyze(self):
        analyze(self)

    def diagnose_mean_curvature(self):
        """Print a compact validation summary for complete-cell mean curvature."""
        required = {
            "complete",
            "int_mean_curv_surface",
            "int_mean_curv_edge",
            "int_mean_curv_total",
        }

        missing = required.difference(self.balls.columns)
        if missing:
            raise ValueError(
                "Missing mean-curvature fields: "
                + ", ".join(sorted(missing))
            )

        complete = self.balls[self.balls["complete"].astype(bool)]

        if complete.empty:
            print("\nNo complete cells available for mean-curvature diagnostics.")
            return

        surface = complete["int_mean_curv_surface"].to_numpy(dtype=float)
        edge = complete["int_mean_curv_edge"].to_numpy(dtype=float)
        total = complete["int_mean_curv_total"].to_numpy(dtype=float)

        identity_error = np.abs(total - (surface + edge))

        print("\n" + "=" * 78)
        print("INTEGRATED MEAN CURVATURE DIAGNOSTIC")
        print("=" * 78)
        print(f"Complete cells: {len(complete):,} / {len(self.balls):,}")
        print()

        print(
            f"{'Component':<12}"
            f"{'Min (A)':>14}"
            f"{'Max (A)':>14}"
            f"{'Mean (A)':>14}"
            f"{'Std (A)':>14}"
        )
        print("-" * 68)

        for name, values in (
                ("Surface", surface),
                ("Edge", edge),
                ("Total", total),
        ):
            print(
                f"{name:<12}"
                f"{values.min():>14.6f}"
                f"{values.max():>14.6f}"
                f"{values.mean():>14.6f}"
                f"{values.std():>14.6f}"
            )

        print()
        print(
            "Maximum |M_total - (M_surface + M_edge)|: "
            f"{identity_error.max():.6e} A"
        )

        # Show only a few extreme cells for inspection.
        print("\nLargest total-M cells:")
        largest = complete.nlargest(5, "int_mean_curv_total")

        for _, ball in largest.iterrows():
            print(
                f"  Ball {int(ball['num']):5d}: "
                f"surface={ball['int_mean_curv_surface']:10.5f}, "
                f"edge={ball['int_mean_curv_edge']:10.5f}, "
                f"total={ball['int_mean_curv_total']:10.5f}"
            )

        print("\nSmallest total-M cells:")
        smallest = complete.nsmallest(5, "int_mean_curv_total")

        for _, ball in smallest.iterrows():
            print(
                f"  Ball {int(ball['num']):5d}: "
                f"surface={ball['int_mean_curv_surface']:10.5f}, "
                f"edge={ball['int_mean_curv_edge']:10.5f}, "
                f"total={ball['int_mean_curv_total']:10.5f}"
            )

        print("=" * 78)

    def diagnose_gaussian_curvature(self):
        """Validate complete AW Gaussian curvature against Gauss-Bonnet."""
        required = {
            "complete",
            "int_gauss_curv",
            "int_gauss_curv_surface",
            "int_gauss_curv_edge",
            "int_gauss_curv_vertex",
            "int_gauss_curv_total",
        }

        missing = required.difference(self.balls.columns)

        if missing:
            raise ValueError(
                "Missing Gaussian-curvature fields: "
                + ", ".join(sorted(missing))
            )

        complete = self.balls[self.balls["complete"].astype(bool)]

        if complete.empty:
            print("\nNo complete cells available for Gaussian-curvature diagnostics.")
            return

        surface = complete["int_gauss_curv_surface"].to_numpy(dtype=float)
        edge = complete["int_gauss_curv_edge"].to_numpy(dtype=float)
        vertex = complete["int_gauss_curv_vertex"].to_numpy(dtype=float)
        total = complete["int_gauss_curv_total"].to_numpy(dtype=float)
        canonical = complete["int_gauss_curv"].to_numpy(dtype=float)

        expected = 4.0 * np.pi
        component_error = np.abs(total - (surface + edge + vertex))
        canonical_error = np.abs(canonical - total)
        gb_error = np.abs(total - expected)

        print("\n" + "=" * 82)
        print("INTEGRATED GAUSSIAN CURVATURE DIAGNOSTIC")
        print("=" * 82)
        print(f"Complete cells: {len(complete):,} / {len(self.balls):,}")
        print(f"Gauss-Bonnet target for genus-0 cell: {expected:.12f}\n")

        print(
            f"{'Component':<12}"
            f"{'Min':>14}"
            f"{'Max':>14}"
            f"{'Mean':>14}"
            f"{'Std':>14}"
        )
        print("-" * 68)

        for name, values in (
                ("Surface", surface),
                ("Edge", edge),
                ("Vertex", vertex),
                ("Total", total),
        ):
            print(
                f"{name:<12}"
                f"{values.min():>14.6f}"
                f"{values.max():>14.6f}"
                f"{values.mean():>14.6f}"
                f"{values.std():>14.6f}"
            )

        print()
        print(
            "Maximum |G_total - (G_surface + G_edge + G_vertex)|: "
            f"{component_error.max():.6e}"
        )
        print(
            "Maximum |G - G_total|:                              "
            f"{canonical_error.max():.6e}"
        )
        print(
            "Maximum |G_total - 4*pi|:                           "
            f"{gb_error.max():.6e}"
        )
        print(
            "Mean    |G_total - 4*pi|:                           "
            f"{gb_error.mean():.6e}"
        )

        order = np.argsort(gb_error)[::-1][:5]

        print("\nLargest Gauss-Bonnet errors:")

        for pos in order:
            ball = complete.iloc[pos]

            print(
                f"  Ball {int(ball['num']):5d}: "
                f"surface={surface[pos]:9.5f}, "
                f"edge={edge[pos]:9.5f}, "
                f"vertex={vertex[pos]:9.5f}, "
                f"total={total[pos]:10.6f}, "
                f"error={gb_error[pos]:.3e}"
            )

        print("=" * 82)

    @verbose_build
    def build(self, surf_res=None, max_vert=None, box_size=None, build_surfs=None, net_type=None,
              calc_verts=None, my_group=None, print_actions=None, print_vert_metrics=False,
              curr_time=None, verts=None, calculate_curvature=True):
        """
        Builds and constructs the complete network structure including vertices, edges, and surfaces.

        This method orchestrates the entire network construction process by:
        1. Sorting and organizing the balls in the network
        2. Finding and verifying vertices
        3. Connecting vertices to form edges
        4. Surfaces between edges
        5. Analyzing the final network structure

        Parameters
        ----------
        print_actions : bool, optional
            If True, prints detailed progress of network construction steps
        net_type : str, optional
            Specifies the network construction algorithm:
            - 'curv': Curved network
            - 'del': Delaunay network
            - 'pow': Power network
        my_group : list, optional
            List of ball indices to include in network construction
        surf_res : float, optional
            Resolution parameter for surface construction
        max_vert : float, optional
            Maximum allowed vertex size in the network
        box_size : float, optional
            Multiplier for the bounding box size
        build_surfs : bool, optional
            If True, constructs surfaces in the network
        calc_verts : bool, optional
            If False, skips vertex calculations when loading existing network
        """
        # Check for the group name
        if self.group_name is None:
            self.group_name = 'Group'
        # Check to see if the only output for the exports is logs
        limit_mem = False
        if self.settings['build_type'] == 'logs':
            limit_mem = True
        timing_enabled = _build_timing_enabled(self)
        self._timing_enabled = timing_enabled
        timing_started = time.perf_counter() if timing_enabled else None
        timing_stages = {}

        def stage_start():
            return time.perf_counter() if timing_enabled else None

        def stage_end(name, started):
            if started is not None:
                timing_stages[name] = time.perf_counter() - started

        def finish_timing():
            if timing_started is not None:
                _emit_build_timing(self, timing_stages, time.perf_counter() - timing_started)

        def finish_provenance():
            if not _aw_provenance_enabled(self):
                return
            try:
                from vorpy.src.network.aw_geometry_reuse import collect_aw_solver_provenance
                self.aw_solver_provenance = collect_aw_solver_provenance(self).as_dict()
            except Exception as error:  # opt-in diagnostics must not alter a solve
                self.aw_solver_provenance = {
                    'schema_version': 1,
                    'enabled': True,
                    'status': 'error',
                    'error': f'{type(error).__name__}: {error}',
                    'completeness': {
                        'completeness_proven': False,
                        'reason': 'provenance collection failed',
                    },
                }

        if getattr(getattr(self, 'sys', None), '_cli_stage_output_enabled', False):
            self.update_progress('Network construction', 0.0)

        # Reuse the System-level spatial index whenever possible. The first
        # full-system Network creates it; subsequent Groups/Interfaces attach it.
        if self.box is None and self.sys is not None:
            self.sys.apply_spatial_index(self)
        if self.box is None:
            checkpoint(self, 'Spatial index')
            stage_started = stage_start()
            self.sort_balls()
            stage_end('spatial_index', stage_started)
        if self.verts is None:
            checkpoint(self, 'Find vertices')
            stage_started = stage_start()
            self.find_verts()
            stage_end('vertex_generation', stage_started)

            if self.verts is None or len(self.verts) == 0:
                max_vert = self.settings.get("max_vert", None)

                print()
                print("=" * 70)
                print("WARNING: No vertices were found.")
                if max_vert is not None:
                    print(f"Maximum allowable vertex radius: {max_vert} A")
                    print(
                        "Try increasing the maximum allowable vertex radius "
                        f"(for example: -s mv {max_vert * 2:g})."
                    )
                else:
                    print(
                        "Consider increasing the maximum allowable vertex radius "
                        "with '-s mv VALUE'."
                    )
                print("=" * 70)
                print()

                finish_timing()
                finish_provenance()
                return
        # Check to see if there are vertices loaded
        if self.verts is None:
            # Find the vertices
            checkpoint(self, 'Find vertices')
            stage_started = stage_start()
            self.find_verts()
            stage_end('vertex_generation', stage_started)
            # Check to see if there are vertices
            if self.verts is None or len(self.verts) == 0:
                finish_timing()
                finish_provenance()
                return
        elif 'vdub' not in self.verts:
            self.metrics['vert'] = 0
            checkpoint(self, 'Mark doublets', f'vertices={len(self.verts):,}')
            self.verts['dub'] = mark_doublets(self.verts)
        else:
            self.metrics['vert'] = 0
        # Connect topology and construct geometry.
        checkpoint(self, 'Connect topology')
        stage_started = stage_start()
        self.connect()
        stage_end('topology', stage_started)
        checkpoint(self, 'Edges + curvature' if self.settings.get('net_type') == 'aw' else 'Edge geometry')
        stage_started = stage_start()
        self.build_edges(compute_curvature=calculate_curvature)
        stage_end('edge_generation', stage_started)
        checkpoint(self, 'Surface geometry')
        stage_started = stage_start()
        self.build_surfaces(not limit_mem, calculate_curvature=calculate_curvature)
        stage_end('surface_construction', stage_started)

        if calculate_curvature and self.settings.get("net_type", "aw") == "aw":
            self.update_progress("Surface orientation", 0.0)
            checkpoint(self, 'Surface orientation')
            stage_started = stage_start()
            self.build_surface_mean_curvature()
            stage_end('surface_orientation', stage_started)
            self.update_progress("Surface orientation", 100.0)

            # Curvature quadrature is already complete. These calls reuse its
            # cache and refresh cell reductions if meshing rejected any faces.
            self.update_progress("Edge mean", 0.0)
            checkpoint(self, 'Edge mean curvature')
            stage_started = stage_start()
            self.build_edge_mean_curvature()
            stage_end('edge_mean_curvature', stage_started)
            self.update_progress("Edge mean", 100.0)

            self.update_progress("Edge Gaussian", 0.0)
            checkpoint(self, 'Edge Gaussian curvature')
            stage_started = stage_start()
            self.build_edge_gaussian_curvature()
            stage_end('edge_gaussian_curvature', stage_started)
            self.update_progress("Edge Gaussian", 100.0)

            self.update_progress("Vertex Gaussian", 0.0)
            checkpoint(self, 'Vertex Gaussian curvature')
            stage_started = stage_start()
            self.build_vertex_gaussian_curvature()
            stage_end('vertex_gaussian_curvature', stage_started)
            self.update_progress("Vertex Gaussian", 100.0)

        checkpoint(self, 'Analyze' if calculate_curvature else 'Geometry completeness')
        stage_started = stage_start()
        if calculate_curvature:
            self.analyze()
            stage_name = 'analysis'
        else:
            analyze_geometry_only(self)
            stage_name = 'completeness_analysis'
        stage_end(stage_name, stage_started)

        if calculate_curvature and self.settings.get("verbose", False):
            if self.settings.get("net_type", "aw") == "aw":
                self.diagnose_mean_curvature()
                self.diagnose_gaussian_curvature()

        finish_timing()
        finish_provenance()

        # Stop the timer and measure the time
        self.metrics['tot'] = now() - self.metrics['start']
        h, m, s = get_time(self.metrics['tot'])
        target_indices = tuple(self.group or ())
        if 'num' in self.balls.columns:
            num_to_position = {
                int(value): position
                for position, value in enumerate(self.balls['num'])
            }
            target_positions = {
                num_to_position[int(target)]
                for target in target_indices
                if int(target) in num_to_position
            }
        else:
            target_positions = {
                int(position) for position in target_indices
                if 0 <= int(position) < len(self.balls)
            }
        num_complete = sum(
            bool(self.balls.iloc[position]['complete'])
            for position in target_positions
        )
        self.target_cell_count = len(target_positions)
        self.complete_target_cell_count = num_complete
        completion_kind = getattr(self, 'completion_kind', None) or "network"
        completion_name = (
            getattr(self, 'progress_network_name', None)
            or getattr(self, 'group_name', None)
        )
        # Normal CLI progress is already at the current cursor; adding a
        # separator newline would leave a visible blank line.
        parent = getattr(self, 'sys', None)
        if parent is None or getattr(parent, 'verbose', False):
            print()
        print(
            '"{}" {} built - {} complete target cell{} ({} target cells), '
            '{:,} source rows, {:,} vertices, {:,} edges, '
            '{:,} surfaces - elapsed {:.2f} s\n'.format(
                completion_name,
                completion_kind,
                num_complete,
                '' if num_complete == 1 else 's',
                len(target_positions),
                len(self.balls),
                len(self.verts),
                len(self.edges),
                len(self.surfs),
                int(h) * 3600 + int(m) * 60 + s,
            ),
            end='',
        )
