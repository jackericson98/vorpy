from itertools import product
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.spatial import ConvexHull, HalfspaceIntersection

from vorpy.src.boundary import prepare_network_geometry
from vorpy.src.geometry.periodic_box import (
    periodic_translations,
    point_in_vertex_box,
    scaled_vertex_region,
    vertex_region_from_cryst1,
)
from vorpy.src.network import Network


CRYST1 = 'CRYST1   39.854   39.854   39.854  60.00  60.00  90.00 P 1           1'


def _reference_cell(site, competitors):
    delta = competitors - site
    squared = np.einsum("ij,ij->i", delta, delta)
    distinct = squared > 0
    planes = np.column_stack((delta[distinct], -squared[distinct] / 2))
    vertices = HalfspaceIntersection(planes, np.zeros(3)).intersections
    hull = ConvexHull(vertices)
    touching = np.isclose(vertices @ planes[:, :3].T, -planes[:, 3])
    face_planes = np.flatnonzero(touching.sum(axis=0) >= 3)
    face_vertices = touching[:, face_planes]
    edges = np.count_nonzero(np.triu((face_vertices.astype(int) @ face_vertices.T) >= 2, k=1))
    contacts = delta[distinct][face_planes]
    return hull, (len(vertices), edges, len(face_planes)), contacts


@pytest.mark.parametrize("angles, topology, area_factor", [
    ((90, 90, 90), (8, 12, 6), 6.0),
    ((60, 60, 90), (14, 24, 12), 3 * np.sqrt(2)),
])
def test_equal_radius_lattice_topology_area_volume_and_stencil(angles, topology, area_factor):
    length = 4
    record = 'CRYST1' + f'{length:9.3f}' * 3 + ''.join(f'{angle:7.2f}' for angle in angles)
    region = vertex_region_from_cryst1(record)
    vectors = np.asarray(region["cell_vectors"])
    site = np.array([8.0, -5.0, 9.0])
    production = np.array([shift for _, shift in periodic_translations(region, site[None])])
    reference_contacts = None
    for shifts in [production, *[np.array(list(product(range(-n, n + 1), repeat=3))) @ vectors
                                 for n in (1, 2)]]:
        hull, counts, contacts = _reference_cell(site, site + shifts)
        assert counts == topology
        assert hull.volume == pytest.approx(abs(np.linalg.det(vectors)))
        assert hull.area == pytest.approx(area_factor * length**2)
        contact_set = {tuple(vector.round(10)) for vector in contacts}
        if reference_contacts is None:
            reference_contacts = contact_set
        assert reference_contacts == contact_set


def test_periodic_images_are_competitors_for_the_primary_site():
    center = (4.5, -2.75, 2.0)
    system = SimpleNamespace(
        balls=[{"loc": center, "rad": 1.2}],
        periodic_images=True,
        periodic_box=vertex_region_from_cryst1(
            'CRYST1    4.000    4.000    4.000  90.00  90.00  90.00 P 1           1'
        ),
    )

    geometry = prepare_network_geometry(system)

    assert tuple(geometry.locations[0]) == center
    offsets = [(0, 0, 0)] + [offset for offset in product((-1, 0, 1), repeat=3) if any(offset)]
    np.testing.assert_allclose(geometry.locations, center + 4 * np.asarray(offsets))
    assert geometry.radii == (1.2,) * 27
    assert geometry.system_indices == (0,) + (None,) * 26
    assert geometry.boundary_indices == tuple(range(1, 27))


@pytest.mark.parametrize("angles, faces", [
    ((60.0, 60.0, 90.0), 12),
    ((70.53, 109.47, 70.53), 14),
])
def test_skew_periodic_cells_fill_one_lattice_volume(angles, faces):
    record = 'CRYST1' + f'{4:9.3f}' * 3 + ''.join(f'{angle:7.2f}' for angle in angles)
    region = vertex_region_from_cryst1(record)
    vectors = np.asarray(region["cell_vectors"])
    fractional = np.array([[0.99, 0.02, 0.35], [0.07, 1.85, -0.4], [0.4, 0.6, 0.8]])
    system = SimpleNamespace(
        balls=[{"loc": point, "rad": 1.2} for point in fractional @ vectors],
        periodic_images=True,
        periodic_box=region,
    )

    geometry = prepare_network_geometry(system)
    locations = np.asarray(geometry.locations)
    assert region["face_count"] == faces
    np.testing.assert_array_equal(locations[:3], fractional @ vectors)
    assert geometry.system_indices[:3] == (0, 1, 2)
    assert all(index is None for index in geometry.system_indices[3:])
    for start in range(3, len(locations), 3):
        prefix, indices, source = geometry.stable_ids[start].split(':', 2)
        assert prefix == 'pbc' and source == geometry.stable_ids[0]
        shift = np.array([int(value) for value in indices.split(',')]) @ vectors
        np.testing.assert_allclose(locations[start:start + 3], locations[:3] + shift)
        np.testing.assert_allclose(np.diff(locations[start:start + 3], axis=0),
                                   np.diff(locations[:3], axis=0))

    system.periodic_images = False
    finite = prepare_network_geometry(system)
    np.testing.assert_array_equal(finite.locations, locations[:3])
    assert finite.system_indices == (0, 1, 2)

    # Equal radii give planar bisectors. Compare two independent wide
    # enumerations, including the case where the first shell is insufficient.
    cells = [_reference_cell(site, locations) for site in locations[:3]]
    volumes = [hull.volume for hull, _, _ in cells]
    for extent in (2, 4):
        shifts = np.array(list(product(range(-extent, extent + 1), repeat=3))) @ vectors
        reference_sites = (locations[:3] + shifts[:, None]).reshape(-1, 3)
        for site, (hull, topology, contacts) in zip(locations[:3], cells):
            reference_hull, reference_topology, reference_contacts = _reference_cell(site, reference_sites)
            assert hull.volume == pytest.approx(reference_hull.volume)
            assert hull.area == pytest.approx(reference_hull.area)
            assert topology == reference_topology
            assert {tuple(point.round(10)) for point in contacts} == {
                tuple(point.round(10)) for point in reference_contacts
            }
    assert sum(volumes) == pytest.approx(abs(np.linalg.det(vectors)))
    if faces == 12:
        first_shell = np.array(list(product((-1, 0, 1), repeat=3))) @ vectors
        first_sites = (locations[:3] + first_shell[:, None]).reshape(-1, 3)
        first_total = sum(_reference_cell(site, first_sites)[0].volume for site in locations[:3])
        assert first_total > sum(volumes)


def test_pbc_cli_exports_in_the_original_coordinate_frame(tmp_path):
    source = tmp_path / "dodecahedron.pdb"
    record = 'CRYST1    4.000    4.000    4.000  60.00  60.00  90.00 P 1           1'
    region = vertex_region_from_cryst1(record)
    vectors = np.asarray(region["cell_vectors"])
    fractional = np.array([
        [.125, .3125, .5], [.8, .2, .65], [.525, .775, .45], [.225, .6, .175],
        [.625, .575, .875], [.85, .15, .125], [.275, .85, .775],
    ])
    original = fractional @ vectors + [8, -5, 9]
    atoms = [
        f"ATOM  {i:5d}  C   GLY A{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C\n"
        for i, (x, y, z) in enumerate(original, 1)
    ]
    source.write_text(record + "\n" + "".join(atoms) + "END\n")
    output = tmp_path / "result"

    result = subprocess.run(
        [sys.executable, "-B", "-m", "vorpy", str(source), "-c", "pbc",
         "-e", "dir", str(output)],
        capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=60,
    )

    assert result.returncode == 0, result.stderr
    assert "7 complete target cells (7 target cells)" in result.stdout
    system_dir = output / source.stem / "system"
    overlay_atoms = [
        line for line in (system_dir / "periodic_atoms.pdb").read_text().splitlines()
        if line.startswith("ATOM")
    ]
    assert overlay_atoms == [line.rstrip("\n") for line in atoms]
    assert (system_dir / "surfs.off").stat().st_size > 0
    volume = next(line for line in (system_dir / "group_info.txt").read_text(encoding="utf-8").splitlines()
                  if line.startswith("Volume:"))
    assert float(volume.split()[1]) == pytest.approx(abs(np.linalg.det(vectors)), abs=1e-5)


def test_rhombic_dodecahedron_rejects_aabb_corner():
    region = vertex_region_from_cryst1(CRYST1)
    center = np.asarray(region['center'])
    box = [[-100.0] * 3, [100.0] * 3, scaled_vertex_region(region, 1.0)]

    assert point_in_vertex_box(center, box)
    assert not point_in_vertex_box(center + [19.0, 19.0, 19.0], box)


def test_cryst1_region_replaces_atom_derived_aabb_limit():
    region = vertex_region_from_cryst1(CRYST1)
    center = np.asarray(region['center'])
    box = [center.tolist(), center.tolist(), scaled_vertex_region(region, 1.0)]

    assert point_in_vertex_box(center + [1.0, 0.0, 0.0], box)


def test_box_multiplier_scales_cryst1_region_about_center():
    region = vertex_region_from_cryst1(CRYST1)
    center = np.asarray(region['center'])
    point = center + [0.0, 0.0, 30.0]

    assert not point_in_vertex_box(
        point, [[-100.0] * 3, [100.0] * 3, scaled_vertex_region(region, 1.0)]
    )
    assert point_in_vertex_box(
        point, [[-100.0] * 3, [100.0] * 3, scaled_vertex_region(region, 1.25)]
    )


def test_orthogonal_cryst1_uses_six_face_cell():
    region = vertex_region_from_cryst1(
        'CRYST1   20.000   30.000   40.000  90.00  90.00  90.00 P 1           1'
    )

    assert region['face_count'] == 6


def test_legacy_aabb_is_unchanged_without_cryst1_region():
    box = [[0.0, 0.0, 0.0], [2.0, 2.0, 2.0]]

    assert point_in_vertex_box([1.0, 1.0, 1.0], box)
    assert not point_in_vertex_box([3.0, 1.0, 1.0], box)


def test_spatial_grid_keeps_cryst1_region_separate_from_corner_array():
    region = vertex_region_from_cryst1(CRYST1)
    network = Network(
        locs=[[0.0, 0.0, 0.0], [40.0, 0.0, 0.0],
              [0.0, 40.0, 0.0], [0.0, 0.0, 40.0]],
        rads=[1.0] * 4,
        settings={'box_size': 0.95, 'vertex_region': region},
    )

    network.sort_balls(num_boxes=8)

    assert np.asarray(network.box['verts']).shape == (2, 3)
    assert network.box['vertex_region']['face_count'] == 12
    assert network.box['vertex_region']['multiplier'] == 0.95
    assert all(
        0 <= index < network.settings['num_splits']
        for indices in network.balls['box'] for index in indices
    )
