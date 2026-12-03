from vorpy.src.group.layers import get_layers
from vorpy.src.group.sort import add_balls
from vorpy.src.group.sort import get_info
from vorpy.src.group.export import group_exports
from vorpy.src.network import Network
from vorpy.src.boundary import (
    CellTarget,
    normalize_cell_target,
    normalize_solvent_mode,
    prepare_network_geometry,
)
from vorpy.src.inputs import read_verts
from vorpy.src.output.draw import DEFAULT_EDGE_RADIUS, DEFAULT_VERTEX_RADIUS


class Group:
    """Group class for managing and analyzing collections of atoms and their properties.

    The Group class serves as a container for selections of atoms, molecules, chains, and residues
    from a molecular system. It provides functionality for network analysis, surface area calculations,
    volume measurements, and layer-based analysis of the selected components.

    Key Features:
    - Network construction and analysis
    - Surface area and volume calculations
    - Center of mass and moment of inertia calculations
    - Layer-based analysis of atoms and surfaces
    - Export capabilities for visualization and analysis

    Attributes:
        sys (Network): The parent system network
        name (str): Name of the group
        dir (str): Output directory for group exports
        net (Network): Network object containing the group's topology
        verts: Vertex information
        ball_ndxs (list): Indices of atoms included in the network
        settings (dict): Network construction settings
        atms (list): List of atoms in the group
        mols (list): List of molecules in the group
        chns (list): List of chains in the group
        rsds (list): List of residues in the group
        sa (float): Surface area of outer surfaces
        vol (float): Volume of atoms' cells
        density (float): Ratio of atom volumes to total space
        mass (float): Total mass of atoms
        com (list): Center of mass coordinates
        vdw_vol (float): Van der Waals volume
        vdw_com (list): Van der Waals center of mass
        spatial_moment (list): Spatial moment tensor
        moi (list): Moment of inertia tensor
        layer_atoms (list): Atoms arranged by layers
        layer_verts (list): Vertices arranged by layers
        layer_edges (list): Edges arranged by layers
        layer_surfs (list): Surfaces arranged by layers
        layer_info (list): Layer-specific information

    Methods:
        __init__: Initialize a new Group instance
        get_settings: Configure network and analysis settings
        set_name: Set a default name for the group
        build: Construct the network for the group
        get_layers: Perform layer-based analysis
        get_info: Gather information about the group
        add_balls: Add atoms to the group
        export: Export group data for visualization

    Examples:
        # Example 1: Basic Group Creation and Analysis
        >>> # Create a group from a system with default settings
        >>> group = Group(sys=my_system, name='protein_A')
        >>> # This creates a new group named 'protein_A' from the system 'my_system'
        >>> # The group is initialized with default network and analysis settings

        # Example 2: Custom Group Creation with Specific Settings
        >>> group = Group(
        ...     sys=my_system,
        ...     name='active_site',
        ...     surf_res=0.1,  # Higher resolution surface
        ...     box_size=2.0,  # Larger box size for analysis
        ...     build_type='surface'  # Only build surface network
        ... )
        >>> # This creates a group with custom settings for more detailed surface analysis

        # Example 3: Adding Atoms and Building Network
        >>> group = Group(sys=my_system, name='ligand_binding')
        >>> # Add specific atoms by their indices
        >>> group.add_balls(atom_indices=[1,2,3,4,5])
        >>> # Build the network with the added atoms
        >>> group.build()
        >>> # This creates a network representation of the selected atoms

        # Example 4: Analysis and Property Calculation
        >>> group = Group(sys=my_system, name='protein_interface')
        >>> group.add_balls(atom_indices=range(100))
        >>> group.build()
        >>> # Calculate group properties
        >>> group.get_info()
        >>> # Access calculated properties
        >>> print(f"Surface area: {group.sa}")  # Prints the total surface area
        >>> print(f"Volume: {group.vol}")       # Prints the total volume
        >>> print(f"Center of mass: {group.com}")  # Prints the center of mass coordinates
        >>> # This demonstrates how to calculate and access basic properties

        # Example 5: Layer Analysis
        >>> group = Group(sys=my_system, name='membrane_protein')
        >>> group.build()
        >>> # Perform layer-based analysis
        >>> group.get_layers(max_layers=3)
        >>> # Access layer information
        >>> print(f"Layer atoms: {group.layer_atoms}")
        >>> print(f"Layer surfaces: {group.layer_surfs}")
        >>> # This shows how to analyze the structure in layers

        # Example 6: Export and Visualization
        >>> group = Group(sys=my_system, name='protein_complex')
        >>> group.build()
        >>> # Export group data for visualization
        >>> group.exports(output_directory='./visualization')
        >>> # This exports the group data for visualization in external tools
        """
    def __init__(self, sys, name=None, atoms=None, molecules=None, chains=None, residues=None,
                 settings=None, build_net=False, surf_res=0.2, box_size=1.25, max_vert=40,
                 build_type='all', net=None, net_type='aw', surf_col='plasma',
                 surf_scheme='int_mean_curv', num_splits=None, print_metrics=True, scheme_factor='log',
                 make_net=True, verts=None, vert_col='red', edge_col='grey', output_directory=None,
                 mode='complete', interfaces=None, interface_metadata=None, parent_interface_id=None,
                 interface_side=None, interface_groups=None, group_id=None,
                 solvent_mode=None, cell_target=None):
        """

        Initialize a Group.

        Parameters
        ----------
        sys
            Parent System containing the complete set of balls and molecular
            classifications.
        name : str, optional
            Human-readable name for the group.
        atoms, molecules, chains, residues : optional
            System-level selections used to populate ``ball_ndxs``.
        settings : dict, optional
            Existing network settings. Missing settings are filled with defaults.
        build_net : bool, optional
            Build the network immediately after initialization.
        make_net : bool, optional
            Create the Network object during initialization without necessarily
            building its vertices, edges, or surfaces.
        verts : optional
            Existing vertices or a path to a vertex file.
        mode : str, optional
            Group construction mode. Expected values currently include
            ``"complete"`` and ``"interface"``.
        interface : Interface, optional
            Interface object that owns this group when the group represents one
            partial side of an interface.
        interface_side : optional
            Identifies which side of the interface this group represents. This may
            be a string such as ``"group1"`` or ``"group2"``, or another identifier
            established by the Interface class.
        interface_groups : tuple or list, optional
            Two collections of system ball indices defining the opposing interface
            selections. These are passed to ``Network`` as ``iface_grps``.
        """

        # ------------------------------------------------------------------
        # Parent system and group identity
        # ------------------------------------------------------------------
        self.sys = sys
        self.name = name
        self.dir = output_directory
        self.group_id = group_id or None

        # ------------------------------------------------------------------
        # Network state
        # ------------------------------------------------------------------
        self.net = net
        self.verts = verts
        # A full-system calculation attaches a read-only NetworkView here;
        # it must remain distinct from an independently built Group Network.
        self.source_network = None
        self.source_view = None
        self.source_view_analysis = None

        # Indices of the system balls whose cells belong to this group.
        self.ball_ndxs = []

        # Settings used to construct and analyze this group's network.
        self.settings = settings
        configured_mode = solvent_mode
        if configured_mode is None and isinstance(settings, dict):
            configured_mode = settings.get("solvent_mode")
        if configured_mode is None:
            configured_mode = getattr(sys, "solvent_mode", None)
        self.solvent_mode = normalize_solvent_mode(configured_mode)
        configured_target = cell_target
        if configured_target is None and isinstance(settings, dict):
            configured_target = settings.get("cell_target")
        if configured_target is None:
            configured_target = getattr(sys, "cell_target", None)
        self.cell_target = normalize_cell_target(configured_target)

        # ------------------------------------------------------------------
        # Interface and partial-network state
        # ------------------------------------------------------------------
        # ------------------------------------------------------------------
        # Interface relationship state
        # ------------------------------------------------------------------
        # A complete group may participate in any number of interfaces.
        # Interface objects are keyed by a stable interface identifier.
        self.interfaces = {} if interfaces is None else interfaces

        # Lightweight descriptions of the group's interface relationships.
        # These records may exist before any Interface or partial network has
        # been constructed.
        self.interface_metadata = (
            {} if interface_metadata is None else interface_metadata
        )

        # ------------------------------------------------------------------
        # System-level molecular classifications
        # ------------------------------------------------------------------
        # These selections must reference objects or indices from the complete
        # parent System rather than objects local to the partial network.
        self.atms = atoms
        self.mols = molecules
        self.chns = chains
        self.rsds = residues

        # ------------------------------------------------------------------
        # Group analysis results
        # ------------------------------------------------------------------
        self.sa = 0
        self.vol = 0
        self.density = 0
        self.mass = 0
        self.com = [0, 0, 0]

        # ------------------------------------------------------------------
        # Surface curvature geometry
        # ------------------------------------------------------------------

        # Area-weighted average curvature over the group's exposed surface
        self.avg_mean_curv = 0.0
        self.avg_gauss_curv = 0.0

        # Integrated curvature over the group's exposed boundary.  The
        # explicit component fields preserve smooth-face values separately.
        self.int_mean_curv_face = 0.0
        self.int_mean_curv_edge = 0.0
        self.int_mean_curv = 0.0
        self.int_mean_curv_sq = 0.0
        self.int_gauss_curv_face = 0.0
        self.int_gauss_curv_edge = 0.0
        self.int_gauss_curv_vertex = 0.0
        self.int_gauss_curv = 0.0
        self.euler_characteristic = None
        self.gauss_bonnet_expected = None
        self.gauss_bonnet_error = None
        self.gauss_bonnet_relative_error = None
        self.boundary_is_complete = False
        self.boundary_is_closed = False
        self.boundary_is_manifold = False
        self.boundary_is_orientable = False
        self.boundary_component_count = 0
        self.boundary_face_count = 0
        self.boundary_edge_count = 0
        self.boundary_vertex_count = 0
        self.boundary_genus = None
        self.boundary_missing_faces = 0
        self.boundary_missing_edges = 0
        self.boundary_missing_vertices = 0
        self.boundary_nonmanifold_edges = 0
        self.boundary_nonmanifold_vertices = 0

        self.vdw_vol = 0
        self.vdw_com = [0, 0, 0]

        self.spatial_moment = [[0]]
        self.moi = [[0]]

        # ------------------------------------------------------------------
        # Layer-analysis results
        # ------------------------------------------------------------------
        # layer_atoms are always parent SYSTEM indices (safe for PDB export).
        # layer_net_atoms are the corresponding NETWORK TOPOLOGY identifiers.
        self.layer_atoms = None
        self.layer_net_atoms = None
        self.layer_verts = None
        self.layer_edges = None
        self.layer_surfs = None
        self.layer_info = None
        self.layer_body_topology = None
        self.layer_time = 0.0

        # ------------------------------------------------------------------
        # Output directory
        # ------------------------------------------------------------------
        # Ensure the parent system has an output directory before group
        # settings are populated, since the system directory is stored in the
        # settings dictionary.
        if self.sys.files['dir'] is None:
            self.sys.set_output_directory()

        # ------------------------------------------------------------------
        # Network settings
        # ------------------------------------------------------------------
        self.get_settings(
            surf_res=surf_res,
            surf_col=surf_col,
            surf_scheme=surf_scheme,
            max_vert=max_vert,
            box_size=box_size,
            net_type=net_type,
            build_type=build_type,
            num_splits=num_splits,
            scheme_factor=scheme_factor,
            print_metrics=print_metrics,
            ball_type=sys.type,
            sys_dir=sys.files['dir'],
            foam_box=sys.foam_box,
            vert_col=vert_col,
            edge_col=edge_col,
            round_to=sys.round_to,
            solvent_mode=self.solvent_mode,
            cell_target=self.cell_target,
        )

        # ------------------------------------------------------------------
        # Group name and selected balls
        # ------------------------------------------------------------------
        # Resolve the human-readable group name.
        if self.name is None:
            self.set_name()

        # Use the resolved name as the default stable identifier.
        if self.group_id is None:
            self.group_id = self.name

        # Convert the supplied atom, residue, chain, and molecule selections
        # into the complete list of system ball indices for this group.
        self.process_inputs()

        # ------------------------------------------------------------------
        # Existing vertex input
        # ------------------------------------------------------------------
        # A string is interpreted as a vertex-file path. Other supported
        # vertex objects are passed directly into Network.
        if isinstance(verts, str):
            self.verts = read_verts(self, verts)

        # ------------------------------------------------------------------
        # Network creation and optional immediate build
        # ------------------------------------------------------------------
        if make_net:
            self.make_net(self.verts)

        if build_net:
            self.build()

    def register_interface(
            self,
            interface_id,
            interface=None,
            other_group=None,
            side=None,
            interface_name=None,
    ):
        """
        Register an interface relationship with this group.

        Metadata is stored even when the Interface object has not yet been
        created or built.
        """
        other_group_id = None
        other_group_name = "surrounding"

        if other_group is not None:
            other_group_id = getattr(other_group, "group_id", other_group.name)
            other_group_name = other_group.name

        self.interface_metadata[interface_id] = {
            "interface_id": interface_id,
            "interface_name": interface_name or interface_id,
            "group_name": self.name,
            "other_group_id": other_group_id,
            "other_group_name": other_group_name,
            "side": side,
            "status": "defined",
            "built": False,
            "partial_group_name": None,
        }

        if interface is not None:
            self.interfaces[interface_id] = interface

    def attach_interface(self, interface_id, interface):
        """
        Attach a constructed Interface object to an existing metadata record.
        """
        self.interfaces[interface_id] = interface

        metadata = self.interface_metadata.setdefault(
            interface_id,
            {
                "interface_id": interface_id,
                "interface_name": interface.name,
                "group_name": self.name,
                "other_group_id": None,
                "other_group_name": None,
                "side": None,
                "status": "defined",
                "built": False,
                "partial_group_name": None,
            },
        )

        metadata["status"] = "created"

    def get_settings(self, surf_res=0.2, surf_col='plasma', surf_scheme='int_mean_curv', scheme_factor='log', max_vert=40,
                     box_size=1.25, net_type='aw', build_type='all', num_splits=1, print_metrics=True, ball_type=None,
                     sys_dir=None, foam_box=None, vert_col='red', edge_col='grey', conc_col=True, round_to=6,
                     edge_width=DEFAULT_EDGE_RADIUS, vertex_size=DEFAULT_VERTEX_RADIUS,
                     solvent_mode=None, cell_target=None):
        """
        Sets the settings for the network building
        """
        # Set up the default values
        defaults = {'surf_res': surf_res, 'surf_col': surf_col, 'surf_scheme': surf_scheme, 'max_vert': max_vert,
                    'box_size': box_size, 'net_type': net_type, 'build_type': build_type, 'num_splits': num_splits,
                    'print_metrics': print_metrics, 'ball_type': ball_type, 'sys_dir': sys_dir, 'foam_box': foam_box,
                    'atom_rad': None, 'scheme_factor': scheme_factor, 'vert_col': vert_col, 'edge_col': edge_col,
                    'edge_width': edge_width, 'vertex_size': vertex_size,
                    'conc_col': conc_col, 'round_to': round_to,
                    'solvent_mode': normalize_solvent_mode(
                        self.solvent_mode if solvent_mode is None else solvent_mode
                    ).value,
                    'cell_target': normalize_cell_target(
                        getattr(self, 'cell_target', cell_target)
                    ).value}
        if getattr(self.sys, 'periodic_images', False):
            # An original site's cell can cross the primary box faces.
            defaults['foam_box'] = None
        elif getattr(self.sys, 'periodic_box', None) is not None:
            defaults['vertex_region'] = self.sys.periodic_box
        # Create the settings dictionary
        if self.settings is None:
            self.settings = defaults
        # Set the settings to their default values
        for setting in defaults:
            if setting not in self.settings or self.settings[setting] is None:
                self.settings[setting] = defaults[setting]

    def set_name(self):
        """
        We are looking for a name that adequately describes the group. For lists of elements > 1, they get a list of
        indices rather than their actual names
        """
        # Set up the names list that is going to be combined
        names = []
        # Get the residue names
        if self.rsds is not None and len(self.rsds) <= 2:
            for res in self.rsds:
                names.append(res.name + str(res.seq))
            self.name = '_'.join(names)
        elif self.sys.name is not None:
            self.name = self.sys.name + '_group_0'
        else:
            self.name = 'group_0'

    # Process inputs method. Goes through the atoms, residues and molecules provided in the group
    def process_inputs(self):
        """
        Processes the inputs to the group and interprets them into atoms
        :return: Sets uo the group for interpretation
        """
        # Set the atoms
        self.atms = self.atms if self.atms is not None else []
        self.rsds = self.rsds if self.rsds is not None else []
        self.chns = self.chns if self.chns is not None else []
        self.mols = self.mols if self.mols is not None else []
        # Check for empty groups
        if len(self.atms + self.rsds + self.chns + self.mols) == 0:
            if self.sys.type == 'balls':
                self.atms = list(range(len(self.sys.balls)))
            else:
                self.rsds = list(range(len(self.sys.residues)))
        # Add the provided atoms to the self.atoms list
        self.add_balls(self.atms)
        for resid in self.rsds:
            if isinstance(resid, int):
                self.add_balls(self.sys.residues[resid].atoms)
            else:
                self.add_balls(resid.atoms)
        for chain in self.chns:
            if isinstance(chain, int):
                self.add_balls(self.sys.chains[chain].atoms)
            else:
                self.add_balls(chain.atoms)
        # Add the residues and chains to the group
        if self.net is not None and 'res' in self.net.atoms:
            for atom in self.atms:
                if self.net.atoms['res'][atom] not in self.rsds:
                    self.rsds.append(self.net.atoms['res'][atom])
        if self.net is not None and 'chn' in self.net.atoms:
            for atom in self.atms:
                if self.sys.net.atoms['chn'][atom] not in self.chns:
                    self.chns.append(self.net.atoms['chn'][atom])
        # Add a Name If none was provided
        if self.name is None:
            # Or if the group is not in the systems list of groups
            if self not in self.sys.groups:
                # Add the group
                self.sys.groups.append(self)
            # Set the name
            self.name = '{}_group_{}'.format(self.sys.name, self.sys.groups.index(self))

    def make_interface(self, other_group=None):
        """
        Create and build an interface network.

        Parameters
        ----------
        other_group : Group or None
            The second interface side. If None, use the surrounding atoms.
        """
        raise NotImplementedError

    def make_net(self, verts=None):
        """
        Create this group's Network object without building its topology.

        For a complete group, ``interface_groups`` is normally None and the
        Network follows the standard group-building path.

        For a partial interface group, ``interface_groups`` contains the two
        opposing collections of system ball indices. The Network stores these
        collections as ``iface_grps`` so vertex construction can require that
        accepted vertices contain balls from both sides of the interface.

        Parameters
        ----------
        verts : optional
            Existing vertex data to attach to the Network. When omitted, the
            Network will calculate vertices when ``build()`` is called.
        """

        geometry = prepare_network_geometry(self.sys, self.solvent_mode)
        system_to_local = {
            int(system_index): local_index
            for local_index, system_index in enumerate(geometry.system_indices)
            if system_index is not None
        }
        missing = sorted(
            set(int(index) for index in self.ball_ndxs) - set(system_to_local)
        )
        if missing:
            raise ValueError(
                "Selected group contains generators excluded by solvent_mode "
                f"{geometry.solvent_mode}: {missing[:5]}"
            )
        if self.cell_target is CellTarget.ALL:
            group_indices = [
                local_index for local_index, system_index in enumerate(geometry.system_indices)
                if system_index is not None
            ]
        else:
            group_indices = [system_to_local[int(index)] for index in self.ball_ndxs]

        self.net = Network(
            # The selected solve universe is retained; molecule-only mode
            # intentionally omits physical solvent generator rows.
            locs=geometry.locations,
            rads=geometry.radii,
            masses=geometry.masses,

            # Cells owned by this Group.
            group=group_indices,

            # Network metadata and construction settings.
            group_name=self.name,
            settings=self.settings,

            # Ball sorting is required before geometric vertex discovery.
            sort_balls=False,

            # Optional pre-existing vertex data.
            verts=verts,

            # Add the system
            system=self.sys,
            generator_system_indices=geometry.system_indices,
            generator_stable_ids=geometry.stable_ids,
            solvent_local_indices=geometry.solvent_local_indices,
            solvent_generator_ids=geometry.solvent_generator_ids,
            solvent_mode=geometry.solvent_mode,
            cell_target=self.cell_target,
            retained_system_indices=geometry.retained_system_indices,
            retained_generator_ids=geometry.retained_generator_ids,
        )
        self.net.boundary_indices = geometry.boundary_indices
        self.net.boundary_config = geometry.boundary_config
        self.net.boundary_mode = getattr(self.sys, "boundary_mode", None)
        self.net.boundary_generators = geometry.boundary_generators
        if geometry.boundary_indices:
            self.net.balls["is_boundary_generator"] = False
            self.net.balls.loc[list(geometry.boundary_indices), "is_boundary_generator"] = True
        self.net.refresh_solvent_provenance()

    def build(self, verts=None, *, calculate_curvature=None):
        """
        Allows user to build the network from the system object.
        """
        self.get_settings()

        if self.net is None:
            self.make_net(verts)

        if getattr(self.net, "loaded_from_logs", False):
            print("Network already loaded from logs; skipping full rebuild.")
            return

        if calculate_curvature is None:
            self.net.build()
        else:
            self.net.build(calculate_curvature=calculate_curvature)

    def mark_interface_built(self, interface_id, partial_group=None):
        """
        Update this group's metadata after its interface side is built.
        """
        metadata = self.interface_metadata[interface_id]
        metadata["status"] = "built"
        metadata["built"] = True

        if partial_group is not None:
            metadata["partial_group_name"] = partial_group.name

    def add_balls(self, ball_list):
        """
        Adds the atoms from a list (mol.atoms, res.atoms, atoms, etc) to the group checking duplicates
        :param ball_list: List of atom objects expected to be added to the group
        :return: The group will have the new atoms integrated
        """
        add_balls(self, ball_list)

    def get_info(self):
        """
        Gets the info for the group to be able to make an output file with said information and also sorts the network
        """
        if getattr(self, "_export_info_ready", False):
            return
        get_info(self)
        if hasattr(self, "_export_info_ready"):
            self._export_info_ready = True

    def get_layers(self, max_layers=50, group_resids=True, build_surfs=True):
        """
        Gets the surrounding layers of the group. Requires the whole network be built
        :param max_layers: The number of layers to go out into the SOL
        :param group_resids: Bool determining whether to keep residues together or not
        :param build_surfs: Bool determining whether to build the surfaces in the network
        :return: All layers with vertices less than the maximum number of layers will be integrated
        """
        get_layers(self, max_layers, group_resids, build_surfs)

    def exports(self, all_=False, atoms=False, atom_surfs=False, atom_edges=False, atom_verts=False, surfs=False,
                sep_surfs=False, shell_surfs=False, edges=False, sep_edges=False, shell_edges=False, verts=False,
                sep_verts=False, shell_verts=False, layers=-1, info=False, surr_atoms=False, surr_resids=False,
                logs=False,
                ext_atoms=False, concave_colors=False, round_to=None, file_type=None, surface_energy=False):
        """
        Exports specified export types for the group
        :param all_: All possible exports for the group will be exported to the group directory
        :param atoms: Exports a new pdb file containing only the atoms of the group
        :param shell: Exports the outer surfaces of the group
        :param surfs: Exports all surfaces in the group as one object
        :param sep_surfs: Exports all surfaces in the group as separate files, named by their atoms
        :param layers: Exports all layers surrounding the group, unless num_layers is specified
        :param info: Exports the information for the group
        :param iface: Exports the interface for the group, bff must be specified first
        :param verts: Exports the vertices of the group as an off file
        :param surr_atoms: Exports outside atoms directly sharing surfaces with the group
        :param surr_resids: Exports the surrounding atoms with complete residues retained
        :param ext_atoms: Exports the outermost atoms in the group's set of atoms (must be a part of shell)
        :param edges: Exports all edges for the group
        :param concave_colors: Exports the concave colors for the surfaces. Default is False
        :param round_to: Decimal precision for numeric log output. Uses the group setting when omitted
        :param file_type: Geometry format for surfaces, edges, and vertices: off, ply, or vtp
        :param surface_energy: Include the experimental representative surface-energy estimate in group_info.txt
        :return: The specified export is placed in the group's directory
        """
        if round_to is None:
            round_to = self.settings.get('round_to', 3)
        if file_type is None:
            file_type = self.settings.get('file_type', 'off')

        group_exports(self, all_=all_, atoms=atoms, atom_surfs=atom_surfs, atom_edges=atom_edges, atom_verts=atom_verts,
                      surfs=surfs, sep_surfs=sep_surfs, shell_surfs=shell_surfs, edges=edges, sep_edges=sep_edges,
                      shell_edges=shell_edges, verts=verts, sep_verts=sep_verts, shell_verts=shell_verts, layers=layers,
                      info=info, surr_atoms=surr_atoms, surr_resids=surr_resids, logs=logs, ext_atoms=ext_atoms,
                      concave_colors=concave_colors,
                      round_to=round_to, file_type=file_type, surface_energy=surface_energy)
