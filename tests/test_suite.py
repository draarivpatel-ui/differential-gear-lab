"""Deterministic verification suite for SpurDiffLab.

Pure Python standard library only.  Run from the repository root with either:

    python3 -m unittest

or

    python3 -m unittest discover -s tests -v
"""

import hashlib
import importlib.util
import json
import math
import re
import struct
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CAD = ROOT / 'cad'
STL_DIR = CAD / 'stl'
INDEX = ROOT / 'index.html'
README = ROOT / 'README.md'
WORKSHEET = ROOT / 'INSTRUCTABLES_WORKSHEET.md'
TAU = math.tau if hasattr(math, 'tau') else math.pi * 2.0

GENERATOR_SPEC = importlib.util.spec_from_file_location(
    'spurdiff_generator', CAD / 'generate_differential.py'
)
gen = importlib.util.module_from_spec(GENERATOR_SPEC)
GENERATOR_SPEC.loader.exec_module(gen)

KIN_SPEC = importlib.util.spec_from_file_location(
    'differential_kinematics', ROOT / 'src' / 'differential_kinematics.py'
)
kin = importlib.util.module_from_spec(KIN_SPEC)
KIN_SPEC.loader.exec_module(kin)


# ---------------------------------------------------------------------------
# Independent binary STL helpers
# ---------------------------------------------------------------------------


def read_binary_stl(path):
    data = path.read_bytes()
    if len(data) < 84 or (len(data) - 84) % 50 != 0:
        raise AssertionError(path.name + ' has invalid binary STL byte length')
    declared = struct.unpack('<I', data[80:84])[0]
    actual = (len(data) - 84) // 50
    if declared != actual:
        raise AssertionError(path.name + ' triangle count does not match byte length')
    triangles = []
    offset = 84
    for _ in range(declared):
        normal = struct.unpack_from('<3f', data, offset)
        offset += 12
        vertices = []
        for _vertex in range(3):
            vertices.append(struct.unpack_from('<3f', data, offset))
            offset += 12
        attribute = struct.unpack_from('<H', data, offset)[0]
        offset += 2
        triangles.append({'normal': normal, 'vertices': vertices, 'attribute': attribute})
    if offset != len(data):
        raise AssertionError(path.name + ' has trailing bytes')
    return {'data': data, 'count': declared, 'triangles': triangles}


def edge_report(triangles):
    """Pair edges on the exact stored float32 vertex tuples, with no rounding."""
    undirected = {}
    directed = {}
    for triangle in triangles:
        vertices = [tuple(vertex) for vertex in triangle['vertices']]
        for index in range(3):
            a = vertices[index]
            b = vertices[(index + 1) % 3]
            key = (a, b) if a <= b else (b, a)
            undirected[key] = undirected.get(key, 0) + 1
            directed[(a, b)] = directed.get((a, b), 0) + 1
    return {
        'boundary_edges': sum(1 for count in undirected.values() if count == 1),
        'non_manifold_edges': sum(1 for count in undirected.values() if count > 2),
        'orientation_breaks': sum(1 for (a, b) in directed if directed.get((b, a), 0) != 1),
        'bad_undirected': [edge for edge, count in undirected.items() if count != 2],
        'bad_directed': [edge for edge, count in directed.items() if count != 1],
        'edge_count': len(undirected),
    }


def signed_triangle_volume(vertices):
    a, b, c = vertices
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    ) / 6.0


def triangle_area(vertices):
    a, b, c = vertices
    ux, uy, uz = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
    vx, vy, vz = (c[0] - a[0], c[1] - a[1], c[2] - a[2])
    cx = uy * vz - uz * vy
    cy = uz * vx - ux * vz
    cz = ux * vy - uy * vx
    return 0.5 * math.sqrt(cx * cx + cy * cy + cz * cz)


def mesh_metrics(mesh):
    xs = []
    ys = []
    zs = []
    volume = 0.0
    min_area = float('inf')
    bad_normals = 0
    nonzero_attributes = 0
    nonfinite = 0
    for triangle in mesh['triangles']:
        vertices = triangle['vertices']
        volume += signed_triangle_volume(vertices)
        min_area = min(min_area, triangle_area(vertices))
        nx, ny, nz = triangle['normal']
        normal_length = math.sqrt(nx * nx + ny * ny + nz * nz)
        if not (0.99 < normal_length < 1.01):
            bad_normals += 1
        if triangle['attribute'] != 0:
            nonzero_attributes += 1
        for vertex in vertices:
            if not all(math.isfinite(component) for component in vertex):
                nonfinite += 1
            xs.append(vertex[0])
            ys.append(vertex[1])
            zs.append(vertex[2])
    return {
        'volume': volume,
        'min_area': min_area,
        'bad_normals': bad_normals,
        'nonzero_attributes': nonzero_attributes,
        'nonfinite_vertices': nonfinite,
        'min_x': min(xs), 'max_x': max(xs),
        'min_y': min(ys), 'max_y': max(ys),
        'min_z': min(zs), 'max_z': max(zs),
        'span_x': max(xs) - min(xs),
        'span_y': max(ys) - min(ys),
        'span_z': max(zs) - min(zs),
    }


def geometric_normal(vertices):
    a, b, c = vertices
    ux, uy, uz = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
    vx, vy, vz = (c[0] - a[0], c[1] - a[1], c[2] - a[2])
    cx = uy * vz - uz * vy
    cy = uz * vx - ux * vz
    cz = ux * vy - uy * vx
    length = math.sqrt(cx * cx + cy * cy + cz * cz)
    if length == 0.0:
        return (0.0, 0.0, 0.0)
    return (cx / length, cy / length, cz / length)


def horizontal_downward_surface_areas(mesh, z_tolerance=1.0e-6):
    """Measure downward-facing horizontal area split by bed contact."""
    bed_contact = 0.0
    unsupported = 0.0
    for triangle in mesh['triangles']:
        nx, ny, nz = geometric_normal(triangle['vertices'])
        if nz > -0.999999 or abs(nx) > 1.0e-6 or abs(ny) > 1.0e-6:
            continue
        z_values = [vertex[2] for vertex in triangle['vertices']]
        if max(z_values) - min(z_values) > z_tolerance:
            continue
        z_level = sum(z_values) / 3.0
        area = triangle_area(triangle['vertices'])
        if abs(z_level) <= z_tolerance:
            bed_contact += area
        elif z_level > z_tolerance:
            unsupported += area
    return {
        'bed_contact_mm2': bed_contact,
        'unsupported_horizontal_mm2': unsupported,
    }


def steep_downward_faces(mesh, limit_deg=45.0):
    """Downward-facing faces above the bed that tilt beyond ``limit_deg``.

    Tilt is measured from a vertical wall (0 deg) towards a flat ceiling
    (90 deg). Returns a list of (area, tilt_deg) read from the stored
    coordinates.
    """
    limit = math.radians(limit_deg) + 1.0e-9
    steep = []
    for triangle in mesh['triangles']:
        a, b, c = triangle['vertices']
        ux, uy, uz = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
        vx, vy, vz = (c[0] - a[0], c[1] - a[1], c[2] - a[2])
        nx, ny, nz = uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx
        length = math.sqrt(nx * nx + ny * ny + nz * nz)
        if length == 0.0 or nz >= 0.0 or a[2] == b[2] == c[2] == 0.0:
            continue
        tilt = math.atan2(-nz, math.hypot(nx, ny))
        if tilt > limit:
            steep.append((0.5 * length, math.degrees(tilt)))
    return steep


def folded_flat_area(mesh, z_tolerance=1.0e-9):
    """Flat area at levels where horizontal faces point both up and down.

    Each horizontal level of these stepped parts is a single shoulder, so it
    faces one way. A triangle folded back over its neighbour adds wrong-way
    area at that level, so the smaller of the two directions is the area the
    surface overlaps itself by. Read from the stored float32 coordinates; the
    bed face is excluded.
    """
    levels = {}
    for triangle in mesh['triangles']:
        a, b, c = triangle['vertices']
        if abs(a[2] - b[2]) > z_tolerance or abs(b[2] - c[2]) > z_tolerance:
            continue
        if abs(a[2]) <= z_tolerance:
            continue
        nz = geometric_normal(triangle['vertices'])[2]
        if abs(nz) < 0.999999:
            continue
        level = levels.setdefault(a[2], [0.0, 0.0])
        level[0 if nz < 0.0 else 1] += triangle_area(triangle['vertices'])
    return sum(min(down, up) for down, up in levels.values())


def self_intersection_count(points):
    count = 0
    examples = []
    total = len(points)
    for first in range(total):
        a1 = points[first]
        a2 = points[(first + 1) % total]
        for second in range(first + 1, total):
            if second == first or second == (first + 1) % total:
                continue
            if first == (second + 1) % total or (first == 0 and second == total - 1):
                continue
            b1 = points[second]
            b2 = points[(second + 1) % total]
            if gen.segments_intersect_open(a1, a2, b1, b2):
                count += 1
                if len(examples) < 4:
                    examples.append((first, second))
    return count, examples


# ---------------------------------------------------------------------------
# Exact kinematics tests
# ---------------------------------------------------------------------------


class ExactKinematicsTests(unittest.TestCase):
    def test_exact_averaging_identity_is_zero_in_all_required_modes(self):
        for mode in ('straight', 'one_wheel_locked', 'counter_rotating'):
            state = kin.exact_mode_state(mode, Fraction(1, 1))
            self.assertEqual(Fraction(0, 1), kin.averaging_residual(state), mode)
            residuals = kin.verify_state(state)
            self.assertEqual(Fraction(0, 1), residuals['averaging_residual'])
            self.assertEqual(Fraction(0, 1), residuals['pinion_pair_residual'])

    def test_exact_averaging_identity_holds_for_deterministic_fraction_grid(self):
        samples = [
            (Fraction(-7, 3), Fraction(11, 5)),
            (Fraction(0, 1), Fraction(17, 8)),
            (Fraction(19, 4), Fraction(0, 1)),
            (Fraction(22, 7), Fraction(-13, 11)),
            (Fraction(1, 1000), Fraction(999, 1000)),
        ]
        for left, right in samples:
            carrier = kin.carrier_average(left, right)
            residual = carrier - (left + right) / 2
            self.assertEqual(Fraction(0, 1), residual)
            self.assertEqual((left + right) / 2, carrier)

    def test_float_witness_residual_is_below_one_e_minus_12(self):
        worst = kin.float_residual_max()
        self.assertLess(worst, 1.0e-12)
        self.assertEqual(0.0, worst)

    def test_required_mode_speed_relationships(self):
        straight = kin.exact_mode_state('straight', Fraction(3, 2))
        self.assertEqual(straight['left'], straight['right'])
        self.assertEqual(straight['carrier'], straight['left'])

        locked = kin.exact_mode_state('one_wheel_locked', Fraction(3, 2))
        self.assertEqual(Fraction(0, 1), locked['right'])
        self.assertEqual(2 * locked['carrier'], locked['left'])

        counter = kin.exact_mode_state('counter_rotating', Fraction(3, 2))
        self.assertEqual(counter['left'], -counter['right'])
        self.assertEqual(Fraction(0, 1), counter['carrier'])

    def test_pinion_chain_matches_generator_rates_in_locked_mode(self):
        state = kin.exact_mode_state('one_wheel_locked', 1.0)
        pinions = kin.pinion_speeds(state)
        self.assertEqual(Fraction(-1, 4), pinions['lower'])
        self.assertEqual(Fraction(9, 4), pinions['upper'])
        rates = gen.locked_mode_rates(gen.make_config())
        self.assertAlmostEqual(float(pinions['lower']), rates['lower_pinion'], places=15)
        self.assertAlmostEqual(float(pinions['upper']), rates['upper_pinion'], places=15)


# ---------------------------------------------------------------------------
# CAD geometry, clearance, and collision audit tests
# ---------------------------------------------------------------------------


class GeometryAndCollisionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.config = gen.make_config()
        cls.audit = gen.full_audit(cls.config, poses=360)

    def test_360_pose_collision_audit_is_zero_and_meets_0_35mm_clearance(self):
        audit = self.audit
        tooth = audit['tooth_interference']
        self.assertEqual(360, tooth['poses_checked'])
        self.assertEqual(1.0, tooth['angle_step_deg'])
        self.assertEqual(0, tooth['collision_count'])
        self.assertEqual([], tooth['collisions'])
        self.assertEqual(0, audit['rigid_body_collision_count'])
        self.assertGreaterEqual(audit['minimum_tooth_clearance_mm'], 0.35)
        self.assertGreaterEqual(audit['minimum_axle_radial_clearance_mm'], 0.35)
        self.assertGreaterEqual(audit['minimum_fdm_clearance_mm'], 0.35)
        self.assertLess(audit['minimum_fdm_clearance_mm'], 0.50)

    def test_every_named_rigid_body_clearance_pair_meets_fdm_limit(self):
        pairs = self.audit['rigid_body_pose_audit']['minimum_clearance_by_pair_mm']
        expected_keys = {
            'meshing_tooth_boundaries_mm',
            'pinion_post_to_pinion_bore_radial_mm',
            'spindle_to_upper_shaft_bore_radial_mm',
            'upper_shaft_outer_to_lower_hub_bore_radial_mm',
            'lower_hub_outer_to_carrier_bore_radial_mm',
            'wrong_tier_sun_to_pinion_neck_radial_mm',
            'active_pinion_to_neighbour_neck_radial_mm',
            'carrier_top_to_lower_sun_bottom_axial_mm',
            'lower_sun_top_to_bridge_bottom_axial_mm',
            'bridge_top_to_upper_sun_bottom_axial_mm',
        }
        self.assertEqual(expected_keys, set(pairs))
        for key, value in pairs.items():
            self.assertGreaterEqual(value, 0.35, key)
        self.assertGreaterEqual(
            self.audit['rigid_body_pose_audit']['minimum_clearance_across_all_checked_pairs_mm'],
            0.35,
        )

    def test_structural_wall_limits_are_enforced(self):
        walls = self.audit['structural_walls']
        self.assertGreaterEqual(walls['pinion_neck_wall_mm'], 2.4)
        self.assertGreaterEqual(walls['upper_shaft_tube_wall_mm'], 2.4)
        self.assertGreaterEqual(walls['lower_hub_tube_wall_mm'], 2.4)
        self.assertGreaterEqual(walls['sun_root_to_bore_wall_mm'], 2.4)
        self.assertGreaterEqual(walls['carrier_stock_beyond_collar_mm'], 2.4)
        self.assertEqual(2.4, self.audit['minimum_structural_wall_mm'])

    def test_z_stack_has_real_gear_engagement_and_axial_separation(self):
        lower_overlap = gen.SUN_GEAR_THICKNESS_MM
        bridge_overlap = gen.BRIDGE_GEAR_THICKNESS_MM
        upper_overlap = gen.SUN_GEAR_THICKNESS_MM
        self.assertGreaterEqual(lower_overlap, 5.0)
        self.assertGreaterEqual(bridge_overlap, 4.0)
        self.assertGreaterEqual(upper_overlap, 5.0)
        axial = self.audit['fits']['axial_separations']
        for value in axial.values():
            self.assertGreaterEqual(value, 0.35)
        self.assertEqual(0.0, self.audit['fits']['intentional_bearing_contacts']['carrier_collar_to_pinion_bottom_gap_mm'])

    def test_collision_positive_control_is_not_vacuous(self):
        inflated = gen.tooth_collision_audit(self.config, poses=12, planet_scale=1.05)
        self.assertEqual(12, inflated['poses_checked'])
        self.assertGreater(inflated['collision_count'], 0)
        self.assertEqual(0.0, inflated['minimum_tooth_boundary_clearance_mm'])
        self.assertTrue(inflated['collisions'][0]['boundary_crossing'])

    def test_tooth_contours_are_simple_ccw_loops(self):
        for name, outline in (
            ('sun', gen.sun_outline(self.config)[0]),
            ('planet', gen.planet_outline(self.config)[0]),
            ('carrier', gen.carrier_outline(self.config)[0]),
        ):
            count, examples = self_intersection_count(outline)
            self.assertEqual(0, count, name + ' self-intersections: ' + repr(examples))
            twice_area = 0.0
            for index, point in enumerate(outline):
                following = outline[(index + 1) % len(outline)]
                twice_area += point[0] * following[1] - following[0] * point[1]
            self.assertGreater(twice_area, 0.0, name + ' contour orientation/area')

    def test_parameter_validation_rejects_unsafe_variants(self):
        with self.assertRaises(ValueError):
            gen.make_config(backlash_mm=0.20)
        with self.assertRaises(ValueError):
            gen.make_config(backlash_mm=0.65)
        with self.assertRaises(ValueError):
            gen.make_config(module_mm=0.0)
        with self.assertRaises(ValueError):
            gen.make_config(sun_teeth=19, planet_teeth=16)
        valid = gen.make_config(module_mm=1.8, backlash_mm=0.75, sun_teeth=22, planet_teeth=18, carrier_teeth=56)
        self.assertEqual(22, valid['sun_teeth'])
        self.assertGreaterEqual(valid['wrong_tier_radial_clearance_mm'], 0.35)

    def test_fabricated_faceted_bores_clear_0_35mm_after_inradius_compensation(self):
        fits = self.audit['fits']
        coax = fits['coaxial_shaft_stack']
        self.assertAlmostEqual(0.4, fits['pinion_post']['radial_clearance_mm'], places=9)
        self.assertAlmostEqual(0.36, coax['spindle_to_upper_shaft_bore_radial_mm'], places=9)
        self.assertAlmostEqual(0.36, coax['upper_shaft_outer_to_lower_hub_bore_radial_mm'], places=9)
        self.assertAlmostEqual(0.36, coax['lower_hub_outer_to_carrier_bore_radial_mm'], places=9)
        self.assertAlmostEqual(2.86, coax['upper_shaft_bore_inradius_mm'], places=9)
        self.assertAlmostEqual(5.76, coax['lower_hub_bore_inradius_mm'], places=9)
        self.assertAlmostEqual(8.76, coax['carrier_bore_inradius_mm'], places=9)

    def test_mesh_phasing_is_documented_and_small_after_pitch_reduction(self):
        phases = gen.mesh_reference_phases(self.config)
        pitch = TAU / self.config['planet_teeth']
        self.assertLess(abs(phases['lower_bridge_timing_offset_rad']), pitch / 2.0)
        self.assertLess(abs(phases['upper_bridge_timing_offset_rad']), pitch / 2.0)
        self.assertIn('lower_bridge_timing_offset_deg', phases)


# ---------------------------------------------------------------------------
# Generated STL and manifest tests
# ---------------------------------------------------------------------------


class BinaryStlTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.manifest = json.loads((CAD / 'dimensions.json').read_text(encoding='utf-8'))
        cls.paths = sorted(STL_DIR.glob('*.stl'))

    def test_complete_kit_file_set_exists(self):
        self.assertEqual(8, len(self.paths))
        names = {path.name for path in self.paths}
        self.assertIn('left_output_sun_20t.stl', names)
        self.assertIn('right_output_sun_20t.stl', names)
        self.assertIn('carrier_frame_ring_drive_48t.stl', names)
        self.assertIn('tabletop_display_cradle.stl', names)
        planet_files = [name for name in names if name.startswith('planet_pinion_pair')]
        self.assertEqual(4, len(planet_files))
        for pair in (1, 2):
            self.assertIn('planet_pinion_pair%d_lower_16t.stl' % pair, names)
            self.assertIn('planet_pinion_pair%d_upper_16t.stl' % pair, names)

    def test_every_binary_stl_is_watertight_positive_and_bed_fitting(self):
        for path in self.paths:
            with self.subTest(path=path.name):
                mesh = read_binary_stl(path)
                self.assertGreater(mesh['count'], 500)
                metrics = mesh_metrics(mesh)
                edges = edge_report(mesh['triangles'])
                self.assertEqual([], edges['bad_undirected'])
                self.assertEqual([], edges['bad_directed'])
                self.assertGreater(metrics['volume'], 0.0)
                self.assertGreater(metrics['min_area'], 1.0e-4)
                self.assertEqual(0, metrics['bad_normals'])
                self.assertEqual(0, metrics['nonzero_attributes'])
                self.assertEqual(0, metrics['nonfinite_vertices'])
                self.assertLessEqual(metrics['span_x'], 180.0)
                self.assertLessEqual(metrics['span_y'], 180.0)
                self.assertGreaterEqual(metrics['min_z'], 0.0)

    def test_manifest_hashes_counts_and_metrics_match_files(self):
        self.assertEqual('spurdifflab.dimensions.v1', self.manifest['schema'])
        self.assertEqual(8, len(self.manifest['parts']))
        for key, part in self.manifest['parts'].items():
            with self.subTest(part=key):
                path = CAD / part['file']
                self.assertTrue(path.is_file())
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
                self.assertEqual(part['sha256'], digest)
                mesh = read_binary_stl(path)
                self.assertEqual(part['triangles'], mesh['count'])
                self.assertEqual(part['bytes'], path.stat().st_size)
                self.assertAlmostEqual(part['signed_volume_mm3'], mesh_metrics(mesh)['volume'], delta=0.005)
                self.assertLessEqual(part['bounds']['span_x_mm'], 180.0)
                self.assertLessEqual(part['bounds']['span_y_mm'], 180.0)

    def test_duplicate_pair_files_make_two_physical_pairs_explicit(self):
        lower1 = (STL_DIR / 'planet_pinion_pair1_lower_16t.stl').read_bytes()
        lower2 = (STL_DIR / 'planet_pinion_pair2_lower_16t.stl').read_bytes()
        upper1 = (STL_DIR / 'planet_pinion_pair1_upper_16t.stl').read_bytes()
        upper2 = (STL_DIR / 'planet_pinion_pair2_upper_16t.stl').read_bytes()
        self.assertEqual(lower1[84:], lower2[84:])
        self.assertEqual(upper1[84:], upper2[84:])
        left = (STL_DIR / 'left_output_sun_20t.stl').read_bytes()
        right = (STL_DIR / 'right_output_sun_20t.stl').read_bytes()
        self.assertNotEqual(left[84:], right[84:])
        left_mesh = read_binary_stl(STL_DIR / 'left_output_sun_20t.stl')
        right_mesh = read_binary_stl(STL_DIR / 'right_output_sun_20t.stl')
        self.assertGreater(mesh_metrics(right_mesh)['volume'], mesh_metrics(left_mesh)['volume'])

    def test_manifest_audit_is_the_same_zero_collision_design(self):
        audit = self.manifest['audit']
        self.assertEqual(360, audit['tooth_interference']['poses_checked'])
        self.assertEqual(0, audit['rigid_body_collision_count'])
        self.assertGreaterEqual(audit['minimum_fdm_clearance_mm'], 0.35)
        self.assertEqual('omega_carrier = 0.5 * (omega_left + omega_right)', self.manifest['kinematics']['identity'])

    def test_sun_gears_print_gear_side_down_without_horizontal_overhangs(self):
        files_by_part = {
            'left_sun': 'left_output_sun_20t.stl',
            'right_sun': 'right_output_sun_20t.stl',
        }
        for part_key, file_name in files_by_part.items():
            with self.subTest(part=part_key):
                mesh = read_binary_stl(STL_DIR / file_name)
                metrics = mesh_metrics(mesh)
                areas = horizontal_downward_surface_areas(mesh)
                self.assertEqual(0.0, metrics['min_z'])
                self.assertEqual(0.0, areas['unsupported_horizontal_mm2'])
                self.assertGreater(areas['bed_contact_mm2'], 100.0)
                metadata = self.manifest['parts'][part_key]['metadata']
                self.assertFalse(metadata['support_required'])
                self.assertEqual(0.0, metadata['unsupported_horizontal_overhang_area_mm2'])
                self.assertAlmostEqual(metadata['bed_contact_area_mm2'], areas['bed_contact_mm2'], delta=1.0e-6)
                self.assertIn('gear-side-down', metadata['print_orientation'])

    def test_every_stl_is_closed_on_its_stored_float32_coordinates(self):
        for path in self.paths:
            with self.subTest(part=path.name):
                edges = edge_report(read_binary_stl(path)['triangles'])
                self.assertEqual(0, edges['boundary_edges'])
                self.assertEqual(0, edges['non_manifold_edges'])
                self.assertEqual(0, edges['orientation_breaks'])

    def test_every_stl_rests_on_its_bed_face(self):
        for key, part in self.manifest['parts'].items():
            with self.subTest(part=key):
                mesh = read_binary_stl(CAD / part['file'])
                self.assertEqual(0.0, mesh_metrics(mesh)['min_z'])
                areas = horizontal_downward_surface_areas(mesh)
                # Real bed contact, not a first layer that is a point or a line.
                self.assertGreater(areas['bed_contact_mm2'], 50.0)
                self.assertAlmostEqual(
                    part['print_orientation']['bed_contact_area_mm2'],
                    areas['bed_contact_mm2'],
                    delta=1.0e-6 * areas['bed_contact_mm2'],
                )

    def test_overhang_beyond_45_degrees_is_limited_to_flat_pinion_shoulders(self):
        for key, part in self.manifest['parts'].items():
            with self.subTest(part=key):
                faces = steep_downward_faces(read_binary_stl(CAD / part['file']))
                area = sum(face[0] for face in faces)
                self.assertAlmostEqual(
                    part['print_orientation']['overhang_beyond_45_deg_mm2'],
                    area,
                    delta=1.0e-6 * max(area, 1.0),
                )
                if key.startswith('planet_pair'):
                    self.assertGreater(area, 0.0)
                    for _face_area, tilt_deg in faces:
                        self.assertGreater(tilt_deg, 89.9)
                else:
                    self.assertEqual(0.0, area)

    def test_no_flat_surface_is_folded_back_on_itself(self):
        by_file = {part['file']: key for key, part in self.manifest['parts'].items()}
        for path in self.paths:
            with self.subTest(part=path.name):
                mesh = read_binary_stl(path)
                self.assertEqual(0.0, folded_flat_area(mesh))
                recorded = self.manifest['parts'][by_file['stl/' + path.name]]['print_orientation']
                self.assertEqual(0.0, recorded['overlapping_flat_area_mm2'])

    def test_folded_face_detector_positive_control_is_not_vacuous(self):
        mesh = read_binary_stl(STL_DIR / 'planet_pinion_pair1_lower_16t.stl')
        self.assertEqual(0.0, folded_flat_area(mesh))
        flipped = 0
        for index, triangle in enumerate(mesh['triangles']):
            a, b, c = triangle['vertices']
            level_is_flat = a[2] == b[2] == c[2] and a[2] > 0.0
            if level_is_flat and geometric_normal(triangle['vertices'])[2] < -0.999999:
                mesh['triangles'][index] = {
                    'normal': triangle['normal'], 'attribute': triangle['attribute'], 'vertices': [a, c, b],
                }
                flipped += 1
                break
        self.assertEqual(1, flipped)
        self.assertGreater(folded_flat_area(mesh), 0.0)

    def test_pinion_overhang_is_the_flat_shoulder_area_with_no_wrong_way_faces(self):
        """The manifest overhang equals the true flat underside, not a gross sum.

        At one level the true downward area is max(down - up, 0): wrong-way
        triangles cancel an equal share of the downward faces beside them. The
        recorded figure sums downward triangles, so it equals the true area
        only while no triangle is folded.
        """
        shoulder = 217.448253
        expected = {'planet_pair1_lower': shoulder, 'planet_pair1_upper': 2.0 * shoulder}
        for key, shoulder_area in expected.items():
            mesh = read_binary_stl(CAD / self.manifest['parts'][key]['file'])
            levels = {}
            for triangle in mesh['triangles']:
                a, b, c = triangle['vertices']
                if not (a[2] == b[2] == c[2] and a[2] > 0.0):
                    continue
                nz = geometric_normal(triangle['vertices'])[2]
                if abs(nz) < 0.999999:
                    continue
                level = levels.setdefault(a[2], [0.0, 0.0])
                level[0 if nz < 0.0 else 1] += triangle_area(triangle['vertices'])
            true_underside = sum(max(down - up, 0.0) for down, up in levels.values())
            recorded = self.manifest['parts'][key]['print_orientation']['overhang_beyond_45_deg_mm2']
            self.assertAlmostEqual(recorded, true_underside, delta=1.0e-6 * max(true_underside, 1.0), msg=key)
            self.assertAlmostEqual(shoulder_area, true_underside, delta=1.0e-3, msg=key + ' flat shoulder count')

    def test_readme_states_the_measured_print_orientation(self):
        text = README.read_text(encoding='utf-8')
        self.assertIn('## Print orientation and support expectations', text)
        for key in ('planet_pair1_lower', 'planet_pair1_upper'):
            overhang = self.manifest['parts'][key]['print_orientation']['overhang_beyond_45_deg_mm2']
            self.assertIn('%.1f mm2' % overhang, text)

    def test_regeneration_is_byte_for_byte_deterministic(self):
        with tempfile.TemporaryDirectory(prefix='spurdifflab-regen-') as temporary:
            temporary = Path(temporary)
            regenerated = gen.generate(temporary, config=gen.make_config(), poses=360)
            self.assertEqual(self.manifest, json.loads((temporary / 'dimensions.json').read_text(encoding='utf-8')))
            self.assertEqual(self.manifest['parts'].keys(), regenerated['parts'].keys())
            for key, part in self.manifest['parts'].items():
                original = (CAD / part['file']).read_bytes()
                copy = (temporary / part['file']).read_bytes()
                self.assertEqual(original, copy, key)
            self.assertEqual((CAD / 'dimensions.json').read_bytes(), (temporary / 'dimensions.json').read_bytes())


# ---------------------------------------------------------------------------
# Offline studio, OpenSCAD reference, and documentation honesty tests
# ---------------------------------------------------------------------------


class StudioAndDocumentationTests(unittest.TestCase):
    def test_index_is_self_contained_and_has_required_interactions(self):
        text = INDEX.read_text(encoding='utf-8')
        self.assertIn('<canvas id="studioCanvas"', text)
        self.assertIn('Straight driving', text)
        self.assertIn('One wheel locked', text)
        self.assertIn('Counter-rotating', text)
        self.assertIn('30 second judge demo', text)
        self.assertIn('Cancel', text)
        self.assertIn('Replay', text)
        self.assertIn('Export SVG', text)
        self.assertIn('Torque split', text)
        self.assertIn('Angular velocity history', text)
        self.assertIn('ω<sub>carrier</sub> = ½(ω<sub>left</sub> + ω<sub>right</sub>)', text)
        self.assertNotIn('fetch(', text)
        self.assertNotIn('XMLHttpRequest', text)
        self.assertNotIn('cdn.', text.lower())
        self.assertNotRegex(text, r'<script[^>]+src=')
        self.assertNotRegex(text, r'<link[^>]+href=')
        self.assertNotRegex(text, r'<img[^>]+src=')

    def test_index_has_balanced_script_and_canvas_markup(self):
        text = INDEX.read_text(encoding='utf-8')
        self.assertEqual(1, text.count('<script>'))
        self.assertEqual(1, text.count('</script>'))
        self.assertIn('requestAnimationFrame(tick)', text)
        self.assertIn('function exportSvg()', text)
        self.assertIn('function demoModeAt(t)', text)
        self.assertIn("if(t<11)return{mode:'straight'", text)
        self.assertIn("if(t<19)return{mode:'one_wheel_locked'", text)
        self.assertIn("if(t<27)return{mode:'counter_rotating'", text)

    def test_openscad_reference_is_dependency_free(self):
        path = CAD / 'spurdiff_reference.scad'
        self.assertTrue(path.is_file())
        text = path.read_text(encoding='utf-8')
        self.assertIn('module lower_pinion()', text)
        self.assertIn('module upper_pinion()', text)
        self.assertIn('module carrier_frame()', text)
        self.assertIn('module display_cradle()', text)
        self.assertNotRegex(text, r'^\s*(use|include)\s*<')

    def test_documentation_is_honest_and_has_no_local_paths_or_pii(self):
        for path in (README, WORKSHEET):
            self.assertTrue(path.is_file(), path.name + ' missing')
            text = path.read_text(encoding='utf-8')
            lower = text.lower()
            self.assertNotIn('/users/', lower)
            self.assertNotIn('/home/', lower)
            self.assertNotRegex(text, r'[A-Za-z]:\\\\')
            self.assertNotRegex(text, r'[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+')
            forbidden = [
                'i printed', 'we printed', 'successfully printed', 'tested on my printer',
                'tested on our printer', 'print time:', 'filament used', 'photograph of the printed',
                'physical prototype', 'as printed in the photo', 'proven on the printer',
            ]
            for phrase in forbidden:
                self.assertNotIn(phrase, lower)

    def test_worksheet_explicitly_declares_cad_render_only_status(self):
        text = WORKSHEET.read_text(encoding='utf-8').lower()
        self.assertIn('cad-render-only', text)
        self.assertIn('no physical print has been made', text)
        self.assertIn('made with math', text)
        self.assertIn('january 25, 2027', text)
        self.assertIn('omega_carrier', text)

    def test_readme_documents_local_only_regeneration_and_tests(self):
        text = README.read_text(encoding='utf-8').lower()
        self.assertIn('python3 cad/generate_differential.py', text)
        self.assertIn('python3 -m unittest', text)
        self.assertIn('zero external dependencies', text)
        self.assertIn('do not claim physical fabrication', text)
        self.assertIn('180', text)


if __name__ == '__main__':
    unittest.main()
