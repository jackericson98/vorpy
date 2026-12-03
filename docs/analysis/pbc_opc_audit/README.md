# Rhombic dodecahedral PBC audit

## Coordinate-frame defect

The OPC input specifies lengths of 39.574 Å and angles of 60°, 60°, and 90°.
The Cartesian row vectors in Å are approximately
`(39.574, 0, 0)`, `(0, 39.574, 0)`, and
`(19.787, 19.787, 27.9830438)`. Their determinant gives **43,824.28613 Å³**.

The PDB reader uses coordinates in Å and reconstructs the lattice from
`CRYST1` angles in degrees. The previous `wrap_periodic_sites` in
`geometry/periodic_box.py` reimaged original sites before
`boundary.prepare_network_geometry` assigned their network positions. The
older parallelepiped solve recorded in `output/OPC_2/system/aw_logs.csv`
moved 1,273 of 4,389 originals by up to 39.574 Å. The intermediate
Wigner–Seitz wrapping also changed the input positions. The evidence is
consistent with individually translating sites to a different representative
of the periodic lattice. The reader and tessellation retained the same length
units and lattice basis throughout.

| Coordinate bounds in Å | Minimum `(x, y, z)` | Maximum `(x, y, z)` |
|---|---|---|
| OPC input and corrected prep | (9.356, 9.431, −13.752) | (50.101, 49.808, 39.445) |
| Previous exported solve | (0.677, 0.587, 0.002) | (58.738, 59.018, 27.975) |

## Pipeline and corrected geometry

1. `inputs/pdb.py` parses atom coordinates and lattice metadata. OPC virtual
   charge sites are excluded through the existing PDB reader.
2. `geometry/periodic_box.py` derives integer lattice translations using the
   source-coordinate span and the lattice Wigner–Seitz region.
   `boundary.prepare_network_geometry` retains original rows and appends
   copies at `source + (i, j, k) @ vectors`. Image IDs contain the source ID
   and signed lattice indices. Image rows have no original system index.
3. `group.Group.make_net` selects targets using the original system indices.
   `Network.sort_balls`, `find_net_verts`, and `find_verts` use the expanded
   Cartesian competitor array. The primary-cell vertex filter is disabled
   during PBC builds, allowing target cells to cross a box face.
4. The existing network vertex, edge, face, and analysis paths construct and
   assess target cells using their local topology IDs. The group exporters
   write surface and atomic results in those Cartesian coordinates.
   `periodic_atoms.pdb` provides the original active sites for the overlay.

The stencil bound follows from nearest-copy dominance. At a point in an
original cell, the owning generator and any competing image on a face must
each be nearest among their copies. This holds for AW, Power, and Primitive
since a generator's copies share its radius. Both displacements from that
point therefore lie inside the centered lattice Wigner–Seitz region.
The separation of the two generators lies inside twice that region.
Adding the span of source-site differences bounds the candidate lattice
translation in fractional coordinates and in the directions of lattice
face normals. The resulting stencil deliberately retains extra candidates.

OPC preprocessing retains 4,389 targets at **0 Å displacement**, generates
403,788 image competitors across 92 lattice translations, and gives
408,177 generators to the solve. The 92 shifts include all 12 face-sharing
and 6 vertex-sharing translations. The previous OPC solve had 566,181
generators. No timing comparison was inferred from those counts.
See the [preprocessing figure](opc-periodic-preprocessing.png)
and [Cartesian translations and magnitudes](opc-translations.csv).

## Controlled validation

- The 4 Å simple-cubic analytical reference had 6 faces, 12 edges, 8
  vertices, 64 Å³ volume, and 96 Å² area. The 4 Å FCC lattice reference had
  12 faces, 24 edges, 14 vertices, 45.254834 Å³ volume, and 67.882251 Å² area.
  The selected, 27-domain, and 125-domain stencils agreed for both references.
- VorPy's actual single-site cubic and FCC solves reported incomplete cells
  in all three schemes. This is a limitation of the existing vertex and
  topology construction at exact lattice degeneracies. These tests validate
  the reference geometry and stencil, and expose the production limitation.
- Seven equal-radius sites in a translated FCC cell completed all seven
  target cells in AW, Power, and Primitive. Every scheme returned a total
  of 45.254834 Å³. The selected, 27-domain, and 125-domain stencils agreed
  on per-cell volume, area, topology counts, and face-neighbor IDs.
  The coordinates read back from the AW overlay matched the source PDB.
  See the [mesh overlay](controlled-aw-overlay.png) and
  [per-cell metrics](controlled-solve-metrics.json).
- Varying those seven site radii from 1.30 to 1.50 Å gave the same stencil
  convergence under all three schemes. All cells completed, and each
  scheme's summed volume was 45.254834 Å³. See the
  [mixed-radius metrics](weighted-solve-metrics.json).
- The 27-domain stencil failed on a separate unwrapped three-site FCC
  reference, returning 67.665469 Å³. The selected, 125-domain, and
  729-domain stencils agreed on 45.254834 Å³ and on area, topology, and
  face neighbors. This case is included in the regression suite.
- The focused tests verify that nonperiodic geometry retains the input
  coordinates and original indices, with no periodic competitors.

The seven-site PDB uses a 4 Å, 60°/60°/90° lattice and a common Cartesian
translation of `(8, −5, 9)` Å. Before translating, the fractional positions
are the rows below divided by four. The mixed-radius PDB uses explicit
`VORPY_BALLS` radii in the last column.

| x | y | z | Radius (Å) |
|--:|--:|--:|--:|
| 0.50 | 1.25 | 2.00 | 1.35 |
| 3.20 | 0.80 | 2.60 | 1.46 |
| 2.10 | 3.10 | 1.80 | 1.30 |
| 0.90 | 2.40 | 0.70 | 1.50 |
| 2.50 | 2.30 | 3.50 | 1.36 |
| 3.40 | 0.60 | 0.50 | 1.42 |
| 1.10 | 3.40 | 3.10 | 1.32 |

The FCC and truncated-octahedron shapes are lattice-domain representations
of triclinic cells. See the [GROMACS PBC reference](https://manual.gromacs.org/2026.2/reference-manual/algorithms/periodic-boundary-conditions.html).

The tests and runs use the standard PDB Cartesian orientation implied by
`CRYST1`. Explicit `SCALE` or `ORIGX` transforms remain unsupported.

## Full OPC AW regression

The corrected run used `python -m vorpy opc -c pbc` with a separate output
directory. AW completed **4,389 target cells**, with **zero incomplete
targets**, using 408,177 total generators. The target volume was
**43,824.88055 Å³**, compared with **43,824.28613 Å³** from the lattice
determinant. The difference was **0.00136%** at the existing mesh and
solver settings. No numerical tolerances were changed.

The solved atomic log and the overlay PDB contain 4,389 original sites at
their exact input coordinates. The image rows participated in neighbor
search and are retained in the checkpoint as competitors. The atomic log
and overlay contain zero image sites. A separate AW distance check found
zero original generator centers dominated by another generator or image.
See the
[coordinate-matched before-and-after overlay](opc-aw-mesh-overlay.png) and
[run measurements](opc-aw-validation.json).
