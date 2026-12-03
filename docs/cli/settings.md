# CLI Settings

Settings are modified with `-s`.

```bash
python vorpy example.pdb -s nt pow and sr 0.05 and mv 80
```

| Setting | Meaning | Example |
|---|---|---|
| `nt` | Network type | `aw`, `pow`, `prm` |
| `sr` | Surface resolution | `0.05` |
| `mv` | Vertex search/build limit | `5`, `10`, `40` |
| `bm` | Bounding-box multiplier | `1.25` |
| `ss` | Surface coloring scheme | scheme-dependent |
| `sc` | Colormap | Matplotlib colormap |

For PDB input with a valid `CRYST1` record, `bm` scales the lattice's centered
Wigner-Seitz cell and candidate Voronoi vertices outside that convex cell are
discarded. Lengths are interpreted in Å and angles in degrees. This supports
orthogonal and triclinic cells, including rhombic-dodecahedron representations.
Without `CRYST1`, VorPy retains the atom-coordinate axis-aligned bounding box.
The filter limits vertex acceptance; it does not add periodic images or create
new boundary faces. Multipliers below `1.0` contract the cell about its center;
for example, `-s bm 0.95` moves every cell plane inward by 5% and retains
approximately 85.7% of the original cell volume.

Use `python -m vorpy cube.pdb -c pbc` to build group networks with periodic
neighbors. VorPy uses the `CRYST1` lengths (Å) and angles (degrees) to derive
lattice translations. All original sites keep their input Cartesian coordinates.
This supports rectangular, rhombic-dodecahedral, and truncated-octahedral boxes.
Water-only inputs default to
`--solvent-mode FULL_SOLVENT --cell-target ALL`.

VorPy selects integer lattice translations from the span of the original sites
and the Wigner–Seitz cell. The stencil can extend beyond the immediately
touching domains.
Images preserve generator radii. Only original sites are
eligible as cell targets. Their cells can cross the primary box faces, so the
`CRYST1` vertex filter is disabled for this build. Periodic images use the
network's numerical boundary generator representation. The solve uses the
existing vertex search limits. Synthetic equal-radius cases for both skew
box shapes are checked against a wider image enumeration and the lattice volume.
The option supports PDB group builds and is incompatible with virtual shells.
The default periodic export writes the mesh and tables before serializing the
checkpoint, which can take longer for systems with many image generators.
Use the original PDB or the exported `periodic_atoms.pdb` to overlay the
original sites on the mesh.

**TODO:** Verify every setting, alias, default, unit, and accepted range against the implementation.
