import os
import sys
import time
import threading
from os import path
from numpy import seterr
from scipy.spatial import cKDTree
from collections import Counter
from vorpy.src.inputs import read_pdb
from vorpy.src.inputs import read_cif
from vorpy.src.inputs import read_gro
from vorpy.src.inputs import read_mol
from vorpy.src.inputs import read_mol2
from vorpy.src.inputs import read_txt
from vorpy.src.inputs import read_net
from vorpy.src.inputs import read_ndx
from vorpy.src.inputs import read_vta
from vorpy.src.inputs import read_verts
from vorpy.src.output import set_sys_dir
from vorpy.src.output import export_sys
from vorpy.src.group import Group
from vorpy.src.interface import Interface
from vorpy.src.GUI.system.radii_adjustments.periodic_table_GUI import elements
from vorpy.src.chemistry import special_radii
from vorpy.src.chemistry import element_radii
from vorpy.src.calculations import compare_networks
from vorpy.src.calculations import get_time
from vorpy.src.boundary import (
    BoundaryConfig,
    has_explicit_water,
    has_explicit_solvent,
    normalize_cell_target,
    normalize_solvent_mode,
    normalize_retained_system_indices,
)


def _progress_label(value):
    """Return a stable display label without falling back to object repr."""
    if isinstance(value, str):
        return value
    if value is None:
        return ""
    for attribute in ("progress_label", "group_name", "name"):
        label = getattr(value, attribute, None)
        if isinstance(label, str) and label.strip():
            return label
    return type(value).__name__


def infer_index_offset(index_map):
    offsets = [
        int(sys_i) - int(log_i)
        for log_i, sys_i in index_map.items()
    ]

    if not offsets:
        return 0

    offset, count = Counter(offsets).most_common(1)[0]

    if count / len(offsets) < 0.95:
        return None

    return offset


def _atom_key_from_row(row):
    return (
        str(row.get("Name", row.get("name", ""))).strip(),
        str(row.get("Residue", row.get("res_name", ""))).strip(),
        str(row.get("Residue Sequence", row.get("res_seq", ""))).strip(),
        str(row.get("Chain", row.get("chain", ""))).strip(),
    )


def _atom_key_relaxed_from_row(row):
    return (
        str(row.get("Name", row.get("name", ""))).strip(),
        str(row.get("Residue", row.get("res_name", ""))).strip(),
        str(row.get("Chain", row.get("chain", ""))).strip(),
    )


def _loc_from_row(row):
    loc = row.get("loc", None)

    if loc is not None:
        return [float(_) for _ in loc]

    if {"X", "Y", "Z"}.issubset(row.index):
        return [float(row["X"]), float(row["Y"]), float(row["Z"])]

    return None


def _dist3(a, b):
    return sum((float(a[i]) - float(b[i])) ** 2 for i in range(3)) ** 0.5


def build_log_to_system_index_map(sys_balls, log_balls, tol=0.01, coord_fallback_tol=0.05):
    start_time = time.perf_counter()
    total = len(log_balls)

    exact_lookup = {}
    relaxed_lookup = {}

    sys_locs = []
    sys_indices = []

    for sys_i, sys_ball in sys_balls.iterrows():
        exact_key = _atom_key_from_row(sys_ball)
        relaxed_key = _atom_key_relaxed_from_row(sys_ball)

        exact_lookup.setdefault(exact_key, []).append(sys_i)
        relaxed_lookup.setdefault(relaxed_key, []).append(sys_i)

        sys_loc = _loc_from_row(sys_ball)
        if sys_loc is not None:
            sys_locs.append(sys_loc)
            sys_indices.append(sys_i)

    sys_tree = cKDTree(sys_locs) if sys_locs else None

    index_map = {}
    used_sys_indices = set()
    mismatches = []

    for count, (_, log_ball) in enumerate(log_balls.iterrows(), start=1):
        if count == 1 or count % 100 == 0 or count == total:
            my_time = time.perf_counter() - start_time
            h, m, s = get_time(my_time)
            percentage = 100.0 * count / total

            print(
                "\rRun Time = {}:{:02d}:{:2.2f} - Process: verifying log/system atom map: {} atoms - {:.2f} %"
                .format(int(h), int(m), round(s, 2), count, percentage),
                end=""
            )

        log_i = int(log_ball["Index"])
        log_key = _atom_key_from_row(log_ball)
        log_key_relaxed = _atom_key_relaxed_from_row(log_ball)
        log_loc = _loc_from_row(log_ball)

        candidate_source = "exact"
        candidates = exact_lookup.get(log_key, [])

        if not candidates:
            candidate_source = "relaxed"
            candidates = relaxed_lookup.get(log_key_relaxed, [])

        candidates = [i for i in candidates if i not in used_sys_indices]

        if not candidates and log_loc is not None and sys_tree is not None:
            candidate_source = "coordinate"

            dist, tree_i = sys_tree.query(log_loc, k=10)

            if not hasattr(dist, "__len__"):
                dist = [dist]
                tree_i = [tree_i]

            candidates = [
                sys_indices[int(i)]
                for d, i in zip(dist, tree_i)
                if int(i) < len(sys_indices)
                   and d <= coord_fallback_tol
                   and sys_indices[int(i)] not in used_sys_indices
            ]

        if not candidates:
            mismatches.append(
                f"Logs Ball {log_i} has no available match in system.\n"
                f"Logs exact key = {log_key}\n"
                f"Logs relaxed key = {log_key_relaxed}\n"
                f"Logs loc = {log_loc}"
            )
            continue

        best_sys_i = None
        best_dist = float("inf")

        if log_loc is not None:
            for sys_i in candidates:
                sys_loc = _loc_from_row(sys_balls.iloc[sys_i])
                if sys_loc is None:
                    continue

                d = _dist3(log_loc, sys_loc)

                if d < best_dist:
                    best_dist = d
                    best_sys_i = sys_i
        else:
            best_sys_i = candidates[0]
            best_dist = 0.0

        allowed_tol = coord_fallback_tol if candidate_source == "coordinate" else tol

        if best_sys_i is None or best_dist > allowed_tol:
            mismatches.append(
                f"Logs Ball {log_i} matched candidate by {candidate_source}, but coordinates do not align.\n"
                f"Logs exact key = {log_key}\n"
                f"Logs relaxed key = {log_key_relaxed}\n"
                f"Logs loc = {[round(_, 3) for _ in log_loc] if log_loc is not None else None}\n"
                f"Closest System Ball {best_sys_i} loc = "
                f"{[round(_, 3) for _ in _loc_from_row(sys_balls.iloc[best_sys_i])] if best_sys_i is not None else None}\n"
                f"Distance = {round(best_dist, 4)}"
            )
            continue

        index_map[log_i] = int(best_sys_i)
        used_sys_indices.add(int(best_sys_i))

    if mismatches:
        raise ValueError(
            "Logs file indices do not align with the current system and could not be remapped.\n\n"
            + "\n\n".join(mismatches[:5])
        )

    return index_map


class System:
    def __init__(self, file=None, files=None, spheres=None, verts_file=None, balls_file=None, network_file=None,
                 index_file=None, frame_files=None, output_directory=None, gui=None, root_dir=None, print_actions=False,
                 atoms=None, residues=None, chains=None, segments=None, groups=None, ifaces=None, simple=False,
                 name=None, make_dir=True, boundary_config=None, solvent_mode=None,
                 retained_system_indices=None, cell_target=None):
        """
        Initialize a new System object for managing molecular systems and networks.

        Attributes
        ----------
        file : str, optional
            Base system file address
        files : dict, optional
            Dictionary containing file paths for various system components
        spheres : list, optional
            List of sphere objects representing atoms or particles
        verts_file : str, optional
            Vertex data file address in vorpy format
        balls_file : str, optional
            Voronota Ball file, triggers Voronota reading of the verts file
        network_file : str, optional
            Network data file address in vorpy format
        index_file : str, optional
            Index file address in GROMACS index format
        frame_files : list, optional
            Files for atom movements
        output_directory : str, optional
            Directory for export files to be output to
        gui : object, optional
            The GUI object (tkinter) associated with loading the system
        root_dir : str, optional
            Root directory for the system
        print_actions : bool, optional
            Tells the system to print or not
        atoms : list, optional
            List holding the atom objects
        residues : list, optional
            List of residues (lists of atoms)
        chains : list, optional
            List of the chains that make up the molecule
        segments : list, optional
            List of segments in the molecule
        groups : list, optional
            List of groups in the system
        ifaces : list, optional
            List of interface objects between groups
        simple : bool, optional
            Indicates the system is simple and is only a shell
        name : str, optional
            Name describing the system
        make_dir : bool, optional
            Create the output directory during initialization (default True).
        retained_system_indices : iterable of int, optional
            Explicit System-global rows to retain as molecular generators even
            when their residue is classified as solvent/ion.

        Methods
        -------
        make_simple():
            Create a simple system with specified components.
        set_files():
            Set the file paths for the system components.
        load_files():
            Load and initialize all system files specified during initialization.
        load_sys():
            Load and set the base file for the system.
        set_radii():
            Set the atom radii in the spheres dataframe.
        load_verts():
            Load vertices from a file into the system.
        load_net():
            Load a previously calculated network into the system.

        Notes
        -----
        This initializes a new System object with the specified files and components.
        If no files are provided, an empty system is created.
        """

        # An initial default shell system
        self.simple = simple  # Simple System       :   Indicates the system is simple and is only a shell

        # Names
        self.name = name  # Name                :   Name describing the system
        self.atom_names = []  # Atom Names          :   List holding the names of the atoms in the system
        self.chn_names = []  # Chain Names         :   List of chain names
        self.res_names = []  # Residue Names       :   List of residue names
        self.ndx_names = []  # Index Names         :   List of names of indices corresponding to ndxs
        self.group_names = []  # Group Names         :   List of names of user groups for to self.groups

        # Data
        self.user_atoms = spheres  # User Atoms          :   User provided locations and radii
        self.type = 'mol'  # Type of file        :   Holds the type of file loaded (mol, coarse, foam)
        self.foam_box = None  # Foam Retaining Box  :   Indicated in file the box that contains all balls
        self.foam_data = None  # Foam Data Info      :   Holds general information from the foam generation
        self.periodic_box = None  # PDB CRYST1 Wigner-Seitz vertex limit

        # Loadable objects
        self.balls = spheres  # Spheres             :   List holding the atom objects
        self.atoms = atoms  # Atoms
        self.residues = residues  # Residues            :   List of residues (lists of atoms)
        self.chains = chains  # Chains              :   List of the chains that make up the molecule
        self.segments = segments  # Segments            :   List of segments in the molecule
        self.sol = None  # Physical solvent container; input readers may initialize it empty.

        # Settings
        self.groups = [] if groups is None else groups  # Groups              :   List of groups in the system
        self.ifaces = [] if ifaces is None else ifaces  # Interfaces          :   List of interface objects between groups

        # Shared geometry discovered while building pairwise interfaces.
        # Keys are canonical, system-index-based topology signatures so the
        # same geometry can be recognized across interfaces and build order.
        self.interface_geometry_cache = {'verts': {}, 'edges': {}, 'surfs': {}}

        # Shared spatial index for all Networks built from this System.
        # The first Network sorts the canonical system balls; later Groups and
        # Interfaces reuse the same grid instead of repeating O(N) ball sorting.
        self.spatial_index_cache = None
        self._spatial_revision = 0
        self.ndxs = None  # Indices             :   List of indices used to create groups
        self.elements = elements  # Elements            :   List of elements with mass, number, radius, group
        self.element_radii = element_radii  # Element Radii       :   Dictionary of elements and their radii
        self.special_radii = special_radii  # Special Radii       :   Dictionary of residues and their atomic radii
        self.boundary_config = boundary_config or BoundaryConfig()
        self.solvent_mode = normalize_solvent_mode(solvent_mode)
        self.cell_target = normalize_cell_target(cell_target)
        self.retained_system_indices = normalize_retained_system_indices(
            retained_system_indices
        )
        self.boundary_generators = ()
        self.boundary_mode = None
        self.round_to = None  # round_to            :   Decimals setting for the whole system
        self.export_type = 'large'  # Export type         :   Holds the type of objects that come out
        self.cmnds = None  # Commands            :   Input commands for the system to be run

        # Set up the file attributes
        self.max_atom_rad = 0  # Max atom rad        :   Largest radius of the system for reference
        self.files = files  # Files               :   Files dictionary referenced for

        # Gui
        self.gui = gui  # GUI                 :   GUI Vorpy object that can be updated through sys
        self.print_actions = print_actions  # Print actions Bool  :   Tells the system to print or not

        # Runtime/progress
        self.run_start = None
        self.run_active = False
        self.run_process = ""
        self.run_progress = 0.0
        self.run_network = None
        self.run_end = None
        self._progress_last_emit = 0.0
        self._progress_last_process = None
        self._progress_line_len = 0

        # Set the files
        if file is not None and not path.splitext(str(file))[1]:
            from vorpy.src.command.interpret import get_file
            resolved_file = get_file(str(file), interactive=False)
            if resolved_file is None:
                raise FileNotFoundError(f'Input file not found: {file}')
            file = resolved_file
        self.set_files(base_file=file, ball_file=balls_file, verts_file=verts_file, ndx_file=index_file,
                       net_file=network_file, file_dir=output_directory, frame_files=frame_files, root_dir=root_dir)

        # Check if the System is simple
        if self.simple:
            self.make_simple()
            return

        # # Initiate the system
        self.start = time.perf_counter()
        self.load_files(make_dir=make_dir)

        seterr(divide='ignore', invalid='ignore')

    def make_simple(self):
        """
        Create a simple system with specified components.

        Notes
        -----
        This method creates a simple system with the specified components.
        All parameters are optional and can be added later.
        """
        # Set the type first
        self.type = 'simple'
        # Set everything to None
        self.load_sys(simple=True)
        self.groups, self.atoms, self.chains, self.residues = [], [], [], []
        # Set the system name
        if self.name is None:
            self.name = 'Test'
        # Set the root directory as the working directory
        self.files['root_dir'] = os.getcwd()
        # Set the output directory
        # self.set_output_directory()

    def finish_run(self):
        self.run_active = False
        self.run_process = "Complete"
        self.run_progress = 100.0
        self.run_network = None
        self.run_end = time.perf_counter()

    def get_run_time(self):
        if self.run_start is None:
            return 0.0

        if self.run_end is not None:
            return self.run_end - self.run_start

        return time.perf_counter() - self.run_start

    def invalidate_spatial_index(self):
        """Invalidate the shared spatial grid after coordinates/radii change."""
        self._spatial_revision += 1
        self.spatial_index_cache = None

    def _spatial_cache_signature(self, net):
        settings = getattr(net, "settings", {}) or {}
        return (
            self._spatial_revision,
            len(self.balls) if self.balls is not None else 0,
            float(settings.get("box_size", 1.25)),
        )

    def cache_spatial_index(self, net):
        """Store a Network's completed full-system spatial index."""
        if net is None or getattr(net, "box", None) is None:
            return False
        balls = getattr(net, "balls", None)
        if balls is None or self.balls is None or len(balls) != len(self.balls):
            return False
        if "box" not in balls.columns:
            return False

        self.spatial_index_cache = {
            "signature": self._spatial_cache_signature(net),
            "box": net.box,
            "ball_boxes": list(balls["box"]),
            "num_splits": (getattr(net, "settings", {}) or {}).get("num_splits"),
        }
        return True

    def apply_spatial_index(self, net):
        """Attach the shared System spatial index to a compatible Network."""
        cache = self.spatial_index_cache
        if not cache or net is None:
            return False
        if cache.get("signature") != self._spatial_cache_signature(net):
            return False
        if len(getattr(net, "balls", [])) != len(self.balls):
            return False

        net.box = cache["box"]
        net.balls["box"] = cache["ball_boxes"]
        if cache.get("num_splits") is not None:
            net.settings["num_splits"] = cache["num_splits"]
        return True

    def start_run(self):
        self.run_start = time.perf_counter()
        self.run_end = None
        self.run_active = True
        self.run_process = "Starting"
        self.run_progress = 0.0
        self.run_network = None

    def update_progress(self, process=None, progress=None, network=None):
        """Update the single system-wide CLI/GUI progress stream.

        CLI rendering is throttled so tight inner loops do not flood stdout or
        materially slow calculations. Process changes and completion events are
        always emitted immediately.
        """
        if self.run_start is None:
            self.start_run()

        if process is not None:
            self.run_process = _progress_label(process)
        if progress is not None:
            self.run_progress = max(0.0, min(float(progress), 100.0))
        if network is not None:
            self.run_network = _progress_label(network)

        now_t = time.perf_counter()
        process_changed = self.run_process != self._progress_last_process
        force = process_changed or self.run_progress >= 100.0

        # GUI callbacks still receive the current state; CLI text is throttled.
        if self.gui is not None and hasattr(self.gui, "update_progress"):
            try:
                self.gui.update_progress(self.run_process, self.run_progress, self.run_network)
            except Exception:
                pass

        pbc_vertices = (
            getattr(self, 'periodic_images', False)
            and self.run_process.startswith('Vertices')
        )
        interactive = getattr(sys.stdout, 'isatty', lambda: False)()
        if not interactive:
            # Live counts change the label, but are still one stage.
            if pbc_vertices and ' / ~' in self.run_process and ' / ~' in (self._progress_last_process or ''):
                force = False
            # Batch dashboards opt into periodic, line-safe progress in logs.
            stream_progress = pbc_vertices or os.environ.get('VORPY_PROGRESS_STREAM') == '1'
            cli_stage_output = bool(getattr(self, '_cli_stage_output_enabled', False))
            if (not getattr(self, 'verbose', False) and not cli_stage_output and not stream_progress) or (
                    not force and (not stream_progress or now_t - self._progress_last_emit < 0.5)):
                self._progress_last_process = self.run_process
                self._progress_line_len = 0
                return
            elapsed = self.get_run_time()
            h = int(elapsed // 3600)
            m = int((elapsed % 3600) // 60)
            sec = elapsed % 60
            network_text = f'{self.run_network} - ' if self.run_network else ""
            print(
                f"{h}:{m:02d}:{sec:05.2f} - {network_text}"
                f"{self.run_process} - {self.run_progress:.2f} %",
                flush=True,
            )
            self._progress_last_emit = now_t
            self._progress_last_process = self.run_process
            self._progress_line_len = 0
            return

        if not getattr(self, 'verbose', False) and self.run_progress >= 100.0:
            if self._progress_line_len:
                print("\r" + (" " * self._progress_line_len) + "\r", end="", flush=True)
            self._progress_last_emit = now_t
            self._progress_last_process = self.run_process
            self._progress_line_len = 0
            return

        # Analysis still updates shared state and remains visible in verbose
        # diagnostics, but normal CLI output has one solve indicator.
        if not getattr(self, 'verbose', False) and str(self.run_process).startswith('Analysis'):
            return

        if not force and (now_t - self._progress_last_emit) < 0.10:
            return

        elapsed = self.get_run_time()
        h = int(elapsed // 3600)
        m = int((elapsed % 3600) // 60)
        sec = elapsed % 60
        network_text = f'{self.run_network} - ' if self.run_network else ""
        if getattr(self, 'verbose', False):
            message = (
                f"{h}:{m:02d}:{sec:05.2f} - "
                f"{network_text}{self.run_process} - "
                f"{self.run_progress:.2f} %"
            )
        else:
            message = (
                f"{h}:{m:02d}:{sec:05.2f} - "
                f"{network_text}{self.run_process} - {self.run_progress:.0f}%"
            )

        # Pad only the difference from the prior line. This prevents stale tail
        # characters without dumping hundreds of spaces into copied transcripts.
        padding = " " * max(0, self._progress_line_len - len(message))
        print("\r" + message + padding, end="", flush=True)
        self._progress_line_len = len(message)
        self._progress_last_emit = now_t
        self._progress_last_process = self.run_process

    def finish_progress_line(self):
        """Leave the terminal ready for an error or ordinary CLI message."""
        if not self._progress_line_len:
            return
        if getattr(sys.stdout, 'isatty', lambda: False)():
            if getattr(self, 'verbose', False):
                print(flush=True)
            else:
                print("\r" + (" " * self._progress_line_len) + "\r",
                      end="", flush=True)
        self._progress_line_len = 0

    def set_files(self, base_file=None, ball_file=None, verts_file=None, net_file=None, ndx_file=None, file_dir=None,
                  frame_files=None, root_dir=None):
        """
        Set the file paths for the system components.

        Parameters
        ----------
        base_file : str, optional
            Base system file address
        ball_file : str, optional
            Ball file address
        verts_file : str, optional
            Vertex data file address in vorpy format
        net_file : str, optional
            Network data file address in vorpy format
        ndx_file : str, optional
            Index file address in GROMACS index format
        file_dir : str, optional
            Directory for export files to be output to
        frame_files : list, optional
            Files for atom movements
        root_dir : str, optional
            Root directory for the system

        Notes
        -----
        This method updates the system's file paths dictionary with the provided values.
        If a parameter is not provided, its corresponding entry in the dictionary remains unchanged.
        """
        # Set the defaults
        defaults = {'base_file': base_file, 'ball_file': ball_file, 'verts_file': verts_file, 'net_file': net_file,
                    'ndx_file': ndx_file, 'dir': file_dir, 'frame_files': frame_files, 'vpy_dir': os.getcwd()}
        # Set the files if they aren't set yet

        # Get the directory two levels up from this file
        if defaults['vpy_dir'] is None or defaults['vpy_dir'][-5:] != 'vorpy':
            current_file_path = os.path.abspath(__file__)
            two_dirs_up = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(current_file_path))))

            # Update the vpy_dir and root_dir in defaults
            defaults['vpy_dir'] = two_dirs_up
            defaults['root_dir'] = two_dirs_up
        # Set the files if they aren't set yet
        if self.files is None:
            self.files = defaults
        # Go through the files and see if they need to be set
        for file in self.files:
            if self.files[file] is None:
                self.files[file] = defaults[file]

    def load_files(self, make_dir=True):
        """
        Load and initialize all system files specified during initialization.

        """
        # Load the system
        if self.files['base_file'] is not None:
            self.load_sys(make_dir=make_dir)

        # elif self.user_atoms is not None:
        #     self.load_sys_atoms()
        elif self.atoms is not None:
            if make_dir:
                self.set_output_directory()
            return

        # Load the network
        if self.files['net_file'] is not None:
            self.load_net()

        # Load the index file
        if self.files['ndx_file'] is not None:
            self.load_ndx()

        # Get the name
        if self.type == 'foam':
            fd = self.foam_data
            self.name = self.foam_data

        # Set the name for the system
        try:
            self.name = path.basename(self.files['base_file'])[:-4]
        except TypeError:
            self.name = "my_system"

        # Set the output directory
        if make_dir and (self.files['dir'] is None or 'No System Chosen' in self.files['dir']):
            self.set_output_directory()

    def load_sys(self, file=None, simple=False, make_dir=True):
        """Load and set the base file for the system.

        This method loads a molecular structure file and sets up the system attributes.
        It supports various file formats including PDB, GRO, MOL, and CIF.

        Parameters
        ----------
        file : str, optional
            Path to the molecular structure file (.pdb, .gro, .mol, .cif)
        simple :
        make_dir :
        """
        # We first need to determine what type of file is being loaded
        if file is not None and file[-3:] == 'csv':
            self.load_net(file=file)
            return

        # If a file is given read the file and set the system attributes
        if file is not None:
            # Set the file
            self.files['base_file'] = file

        # Set the name of the system
        if self.files['base_file'] is not None:
            self.name = path.basename(self.files['base_file'])[:-4].capitalize()
        else:
            self.files['base_file'] = 'No File Loaded'
            self.name = self.files['base_file']

        # Read PDB file
        if self.files['base_file'][-3:] == "pdb":
            read_pdb(self)

        # Read CIF file
        elif self.files['base_file'][-3:] == "cif":
            read_cif(self)

        # Read GRO file
        elif self.files['base_file'][-3:] == "gro":
            read_gro(self)

        # Read MOL file
        elif self.files['base_file'].endswith(('.mol', '.sdf')):
            read_mol(self)

        # Read Mol2 file
        elif self.files['base_file'].endswith('.mol2'):
            read_mol2(self)

        # Read a txt file
        elif self.files['base_file'][-3:] == 'txt':
            read_txt(self)

        # Name the system
        if self.name is None:
            self.name = path.basename(self.files['base_file'])[:-4]

        # Set the system directory
        if not simple and make_dir:
            self.set_output_directory()

        # If the system wants its actions printed
        if self.print_actions and not simple:
            print("{} loaded - {} atoms, {} residues, {} chain{}, "
                          .format(self.name, len(self.atoms) if self.atoms is not None else len(self.balls),
                                  len(self.residues), len(self.chains), 's' if len(self.chains) > 1 else ''))

    @property
    def has_explicit_solvent(self):
        """Whether loaded physical atoms include a recognized solvent/ion residue."""
        return has_explicit_solvent(self.balls)

    @property
    def has_explicit_water(self):
        """Whether loaded physical atoms include explicit water molecules."""
        return has_explicit_water(self.balls)

    def set_radii(self, my_element_radii=None, my_special_radii=None):
        """Set the atom radii in the spheres dataframe.

        This function assigns radii to atoms in the spheres dataframe based on either
        element-specific radii or special radii defined for specific residues and atoms.

        Parameters
        ----------
        my_element_radii : dict, optional
            Dictionary mapping element symbols to their radii
        my_special_radii : dict, optional
            Dictionary mapping residue names to dictionaries of atom names and their radii

        Notes
        -----
        If both parameters are None, the function will use the system's default
        element_radii and special_radii attributes.
        """
        # First check to see of the spheres actually exist
        if self.balls is None or len(self.balls) == 0 or self.type != 'mol':
            return
        # Check if the user has identified some element radii they want to assign
        if my_element_radii is not None:
            # Go through the basic elemental radii to cover all atoms
            for element in my_element_radii:
                self.balls.loc[self.balls['element'] == element, 'rad'] = my_element_radii[element]
            # Check if we need to return
            if my_special_radii is None:
                return
        # Check if the user set the special radii
        if my_special_radii is not None:
            # Go through the special radii and assign radii based on the residue and name of the atom.
            for residue in my_special_radii:
                for name in my_special_radii[residue]:
                    self.balls.loc[(self.balls['res_name'] == residue) & (self.balls['name'] == name), 'rad'] \
                        = my_special_radii[residue][name]
        # If no special or element radii were specified, call the method with the system's special and element radii
        if my_special_radii is None and my_element_radii is None:
            self.set_radii(my_element_radii=self.element_radii, my_special_radii=self.special_radii)

    def load_verts(self, file=None, vta_ball_file=None):
        """Load vertices from a file into the system.

        This function loads vertex data from either a vorpy-specific vertices file or a Voronota-generated file.
        The function can handle both vorpy-generated vertices and Voronota-generated vertices when provided
        with the appropriate ball file.

        Parameters
        ----------
        file : str, optional
            Path to the main vertices file. Can be either vorpy-generated or Voronota-generated.
        vta_ball_file : str, optional
            Path to the Voronota ball file. If provided, triggers Voronota-specific reading of the vertices file.

        Notes
        -----
        If vta_ball_file is None, the function assumes a vorpy-specific vertices file and creates a group
        if none exists. If vta_ball_file is provided, the function uses Voronota-specific reading methods.
        """
        # Check for a loaded vertex file
        if file is not None:
            self.files['verts_file'] = file

        # If just verts we are loading vorpy verts
        if vta_ball_file is None:
            if self.groups is None:
                self.create_group()
            self.groups[0].verts = read_verts(self.groups[0], file)
        else:
            # If a ball file is loaded as well, this is a Voronota deal
            read_vta(self, vert_file=file, ball_file=vta_ball_file)

    def load_net(self, file=None, group=None, rebuild_edges=True, rebuild_surfs=True, analyze=True, store_points=True):
        """
        Load a previously calculated logs/network file into a Group network.
        """
        if file is not None:
            self.files["net_file"] = file

        if self.files["net_file"] is None:
            raise ValueError("No network file provided.")

        if self.groups is None or len(self.groups) == 0:
            self.create_group(make_net=True)

        if group is None:
            group = self.groups[0]

        if group.net is None:
            group.make_net()

        read_net(
            group,
            group.net,
            self.files["net_file"],
            rebuild_edges=rebuild_edges,
            rebuild_surfs=rebuild_surfs,
            analyze=analyze,
            store_points=store_points,
        )

        if self.print_actions:
            print(
                f"\r{self.name} network loaded - "
                f"{len(group.net.verts)} verts, {len(group.net.edges)} edges, {len(group.net.surfs)} surfs\n",
                end=""
            )

        return group.net

    def load_group_logs(self, group_name, file, rebuild_edges=True, rebuild_surfs=True, analyze=True,
                        store_points=True):
        """
        Load a logs file into a specific group.

        Supports logs whose atom indices do not directly align with the currently
        loaded system by building a log-index -> system-index map.
        """
        from vorpy.src.inputs.logs import read_logs

        if self.balls is None or len(self.balls) == 0:
            raise ValueError("Load a ball/base file before loading group logs.")

        log_data = read_logs(file, all_=True)
        log_balls = log_data["atoms"]

        log_to_sys_index = build_log_to_system_index_map(self.balls, log_balls)
        index_offset = infer_index_offset(log_to_sys_index)

        print(f"\nDetected log/system index offset: {index_offset}")

        if self.groups is None:
            self.groups = []

        group = None
        for existing_group in self.groups:
            if existing_group.name == group_name:
                group = existing_group
                break

        if group is None:
            self.create_group(make_net=True)
            group = self.groups[-1]
            group.name = group_name

        if group.net is None:
            group.make_net()

        read_net(
            group,
            group.net,
            file,
            rebuild_edges=rebuild_edges,
            rebuild_surfs=rebuild_surfs,
            analyze=analyze,
            store_points=store_points,
            index_map=log_to_sys_index,
            index_offset=index_offset,
        )

        group.name = log_data["group data"].get("Name", group_name)

        loaded_ball_indices = sorted(log_to_sys_index.values())

        group.loaded_log_ball_indices = loaded_ball_indices
        group.ball_ndxs = loaded_ball_indices
        group.log_to_sys_index = log_to_sys_index

        return group

    def load_ndx(self, file=None):
        """Load GROMACS index files into the system.

        Parameters
        ----------
        file : str, optional
            Path to the GROMACS index file to be loaded.

        Notes
        -----
        This method reads GROMACS index files and stores them in the system's ndxs attribute.
        If print_actions is enabled, it will print confirmation of the loaded indices.
        """
        # Read the ndx file
        read_ndx(self, file=file)

        # If the system wants its actions printed
        if self.print_actions:
            print("{} indices loaded - {} indices total".format(self.name, len(self.ndxs)))

    def print_info(self):
        """
        Print system information including atom, residue, and chain counts.

        Notes
        -----
        Output includes:
        - Total number of atoms
        - Total number of residues
        - Chain information with atom and residue counts
        - Solute information if present
        """
        atoms_var = str(len(self.balls)) + " Atoms"
        resids_var = str(len(self.residues)) + " Residues"
        chains_var = str(len(self.chains)) + " Chains: " + ", ".join(["{} - {} atoms, {} residues"
                                                                     .format(_.name, len(_.atoms), len(_.residues)) for
                                                                      _ in self.chains])
        sol_var = ""
        if self.sol is not None:
            sol_var = self.sol.name + " - " + str(len(self.sol.residues)) + " residues"
        print(atoms_var, resids_var, chains_var, sol_var)

    def create_group(self, atoms=None, residues=None, chains=None, make_net=False):
        """
        Create a new group in the system.

        Parameters
        ----------
        atoms : list, optional
            List of atoms to include in the group
        residues : list, optional
            List of residues to include in the group
        chains : list, optional
            List of chains to include in the group
        make_net : bool, optional
            Whether to create a network for the group

        Returns
        -------
        Group
            The newly created group object

        Notes
        -----
        If no groups exist, a new groups list will be created.
        The group will be added to the system's groups list.
        """
        # Check to see of any groups have been made
        if self.groups is None:
            self.groups = []
        # Create the group
        self.groups.append(Group(sys=self, atoms=atoms, residues=residues, chains=chains, make_net=make_net))

    def compare_networks(self, group1, group2, data_file=None):
        """Compare two networks and analyze their differences.

        Parameters
        ----------
        group1 : Group
            First group containing a network to compare
        group2 : Group
            Second group containing a network to compare
        data_file : str, optional
            Path to file where comparison data should be saved

        Returns
        -------
        None

        Notes
        -----
        This method compares the networks of two groups and analyzes their structural
        differences. The comparison can be saved to a data file if specified.
        """
        compare_networks(self, group1, group2, data_file)

    @staticmethod
    def _freeze_cache_value(value):
        """Convert dataframe cell values into deterministic hashable values."""
        if hasattr(value, "tolist"):
            value = value.tolist()

        if isinstance(value, dict):
            return tuple(
                sorted(
                    (key, System._freeze_cache_value(item))
                    for key, item in value.items()
                )
            )

        if isinstance(value, (list, tuple, set)):
            return tuple(System._freeze_cache_value(item) for item in value)

        try:
            # Normalize NumPy scalar types without importing NumPy here.
            return value.item()
        except AttributeError:
            return value

    @classmethod
    def _interface_geometry_key(cls, kind, row, round_to=8):
        """Return a canonical cache key for one interface topology row."""
        balls = tuple(sorted(int(ball) for ball in row.get('balls', [])))

        if kind == 'verts':
            loc = row.get('loc', [])
            loc = tuple(round(float(value), round_to) for value in loc)
            rad = round(float(row.get('rad', 0.0)), round_to)
            dub = cls._freeze_cache_value(row.get('dub', row.get('vdub', None)))
            return balls, loc, rad, dub

        if kind == 'edges':
            verts = tuple(sorted(int(vert) for vert in row.get('verts', [])))
            return balls, verts

        if kind == 'surfs':
            verts = tuple(sorted(int(vert) for vert in row.get('verts', [])))
            edges = tuple(sorted(int(edge) for edge in row.get('edges', [])))
            return balls, verts, edges

        raise ValueError(f'Unsupported interface geometry kind: {kind}')

    def cache_interface_geometry(self, interface):
        """Merge a completed interface network into the shared geometry cache.

        Cached rows retain their original network data and a set of interface
        identifiers recording where the geometry was observed. All defining
        ball indices remain system-global.
        """
        if interface.net is None:
            return

        for kind in ('verts', 'edges', 'surfs'):
            frame = getattr(interface.net, kind, None)

            if frame is None or len(frame) == 0:
                continue

            cache = self.interface_geometry_cache[kind]

            for source_index, row in frame.iterrows():
                row_dict = row.to_dict()
                key = self._interface_geometry_key(kind, row_dict)
                cached = cache.get(key)

                if cached is None:
                    cache[key] = {
                        'data': row_dict,
                        'source_index': int(source_index),
                        'interfaces': {interface.interface_id},
                    }
                else:
                    cached['interfaces'].add(interface.interface_id)

    def get_cached_interface_geometry(self, kind, group1_indices=None, group2_indices=None):
        """Return cached rows, optionally restricted to a requested interface.

        A row matches a requested interface only when its defining balls contain
        at least one member of each side. This method returns cache records, not
        a Network dataframe, because cached geometry must be integrated into the
        vertex traversal rather than treated as a complete preloaded network.
        """
        if kind not in self.interface_geometry_cache:
            raise ValueError(f'Unsupported interface geometry kind: {kind}')

        side1 = None if group1_indices is None else set(group1_indices)
        side2 = None if group2_indices is None else set(group2_indices)
        matches = []

        for record in self.interface_geometry_cache[kind].values():
            balls = set(int(ball) for ball in record['data'].get('balls', []))

            if side1 is not None and balls.isdisjoint(side1):
                continue

            if side2 is not None and balls.isdisjoint(side2):
                continue

            matches.append(record)

        return matches

    def clear_interface_geometry_cache(self):
        """Remove all geometry accumulated from previous interface builds."""
        for cache in self.interface_geometry_cache.values():
            cache.clear()

    def make_interfaces(self, interface_pairs, *, analyze_waters=True,
                        calculate_curvature=None):
        """
        Create and build the requested interfaces.

        Parameters
        ----------
        interface_pairs : iterable
            Iterable of ``(group1, group2)`` pairs. ``group2`` may be None when
            constructing an interface against the surrounding system.
        """
        interface_pairs = list(interface_pairs)
        existing_ids = {
            str(getattr(interface, 'interface_id', ''))
            for interface in (self.ifaces or [])
        }
        planned_ids = set()

        # Validate the target set before constructing any Interface objects.
        # Interface IDs are unordered physical identities, while the stored
        # group selections remain ordered for Results/views.  Rejecting a
        # duplicate here prevents two targets from sharing an archive/output
        # identity and makes overlap/empty-selection failures deterministic.
        for group1, group2 in interface_pairs:
            group1_indices = {
                int(index) for index in (getattr(group1, 'ball_ndxs', ()) or ())
            }
            if not group1_indices:
                raise ValueError('Interface group A must contain at least one generator.')
            if group2 is None:
                interface_id = f"{getattr(group1, 'group_id', None) or group1.name}__surrounding"
            else:
                group2_indices = {
                    int(index) for index in (getattr(group2, 'ball_ndxs', ()) or ())
                }
                if not group2_indices:
                    raise ValueError('Interface group B must contain at least one generator.')
                overlap = group1_indices.intersection(group2_indices)
                if overlap:
                    raise ValueError(
                        'Interface groups must be disjoint; overlapping generators: '
                        f'{sorted(overlap)}'
                    )
                group1_id = str(getattr(group1, 'group_id', None) or group1.name)
                group2_id = str(getattr(group2, 'group_id', None) or group2.name)
                interface_id = '__'.join(sorted((group1_id, group2_id)))
            if interface_id in existing_ids or interface_id in planned_ids:
                raise ValueError(
                    f'Duplicate interface target identity: {interface_id}'
                )
            planned_ids.add(interface_id)

        num_interfaces = len(interface_pairs)
        for i, (group1, group2) in enumerate(interface_pairs):
            name1 = group1.name
            name2 = group2.name if group2 is not None else "surrounding"

            self.update_progress(
                process=f'interface "{name1}" <-> "{name2}"',
                progress=100.0 * i / num_interfaces,
            )

            interface = Interface(
                sys=self,
                group1=group1,
                group2=group2,
            )

            interface.build(
                analyze_waters=analyze_waters,
                calculate_curvature=calculate_curvature,
            )
            self.ifaces.append(interface)

    def set_output_directory(self, directory=None, *, fail_if_exists=False):
        """
        Set the output directory for system exports.

        Parameters
        ----------
        directory : str, optional
            Path to the directory where system files will be exported
        fail_if_exists : bool, optional
            Atomically reserve the requested directory and fail if it exists.

        Notes
        -----
        If no directory is specified, a default directory will be used.
        The directory will be created if it doesn't exist.
        """
        set_sys_dir(self, dir_name=directory, fail_if_exists=fail_if_exists)

    def exports(self, all_=False, pdb=False, set_atoms=False, info=False, mol=False, cif=False, xyz=False, txt=False):
        """Export system data in various formats.

        This method prepares the output directory and system for export in the specified formats.
        It ensures consistent output formatting across different export types.

        Parameters
        ----------
        all_ : bool, optional
            If True, export in all available formats
        pdb : bool, optional
            If True, export as PDB file
        set_atoms : bool, optional
            If True, modify atom properties before export
        info : bool, optional
            If True, export system information
        mol : bool, optional
            If True, export as MOL file
        cif : bool, optional
            If True, export as CIF file
        xyz : bool, optional
            If True, export as XYZ file
        txt : bool, optional
            If True, export as text file

        Returns
        -------
        None

        Notes
        -----
        The output directory must be set before calling this method.
        """
        # Export the system (/System/sys_funcs/output)
        export_sys(self, all_=all_, pdb=pdb, set_atoms=set_atoms, info=info, mol=mol, cif=cif, xyz=xyz, txt=txt)
