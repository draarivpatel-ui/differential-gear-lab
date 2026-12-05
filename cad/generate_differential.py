#!/usr/bin/env python3
"""Parametric binary-STL generator for the SpurDiffLab planar differential.

Pure Python standard library only; all dimensions are millimetres.  The model is
an educational planar spur-gear differential: two coaxial 20-tooth output sun
gears occupy separate z tiers, while two balanced pairs of stepped 16-tooth
planet pinions join the tiers through a central pinion-pinion mesh.  A toothed
carrier ring holds four integral posts, and a simple circular cradle provides a
tabletop spindle.

The script writes print-oriented binary STL files plus dimensions.json beside
itself.  Print-coordinate z=0 is the bed for every part.  Assembly z offsets
are data in dimensions.json, not implicit transformations in the STL files.
"""

import argparse
import bisect
import hashlib
import json
import math
import struct
from pathlib import Path

TAU = math.tau if hasattr(math, 'tau') else math.pi * 2.0
ROOT = Path(__file__).resolve().parent
EPS = 1.0e-12

# Default printable design family.
DEFAULT_MODULE_MM = 2.0
DEFAULT_BACKLASH_TOTAL_MM = 0.75
DEFAULT_SUN_TEETH = 20
DEFAULT_PLANET_TEETH = 16
DEFAULT_CARRIER_TEETH = 48
PRESSURE_ANGLE_DEG = 20.0
PRESSURE_ANGLE = math.radians(PRESSURE_ANGLE_DEG)

# Faceting density.  These exact polylines are used for both fabrication and
# the interference audit; there is no separate hidden idealized surface.
FLANK_SAMPLES = 5
TIP_SEGMENTS = 4
ROOT_SEGMENTS = 2

# Required print/design limits.
BED_LIMIT_X_MM = 180.0
BED_LIMIT_Y_MM = 180.0
MIN_FDM_CLEARANCE_MM = 0.35
MIN_STRUCTURAL_WALL_MM = 2.4

# Moving-stack z dimensions in the carrier-local assembly frame.
CARRIER_PLATE_THICKNESS_MM = 4.0
LOWER_SUN_BOTTOM_Z_MM = 5.0
SUN_GEAR_THICKNESS_MM = 6.0
LOWER_SUN_TOP_Z_MM = LOWER_SUN_BOTTOM_Z_MM + SUN_GEAR_THICKNESS_MM
PINION_SUPPORT_FREE_TAPER_MM = 5.5
BRIDGE_BOTTOM_Z_MM = LOWER_SUN_TOP_Z_MM + PINION_SUPPORT_FREE_TAPER_MM
BRIDGE_GEAR_THICKNESS_MM = 4.0
BRIDGE_TOP_Z_MM = BRIDGE_BOTTOM_Z_MM + BRIDGE_GEAR_THICKNESS_MM
UPPER_SUN_BOTTOM_Z_MM = BRIDGE_TOP_Z_MM + PINION_SUPPORT_FREE_TAPER_MM
UPPER_SUN_TOP_Z_MM = UPPER_SUN_BOTTOM_Z_MM + SUN_GEAR_THICKNESS_MM
PINION_BOTTOM_Z_MM = LOWER_SUN_BOTTOM_Z_MM
PINION_TOP_Z_MM = UPPER_SUN_TOP_Z_MM
PINION_PRINT_HEIGHT_MM = PINION_TOP_Z_MM - PINION_BOTTOM_Z_MM

# Bearing and support dimensions.  Nominal clearances are checked using the
# faceted bore inradius, not just these construction radii.
PINION_POST_RADIUS_MM = 3.0
PINION_BORE_RADIUS_MM = 3.4
PINION_COLLAR_RADIUS_MM = 5.8
PINION_COLLAR_EMBED_MM = 0.4
PINION_POST_TOP_Z_MM = PINION_TOP_Z_MM + 0.4

# Nested printed coaxial output-shaft dimensions.  The fixed cradle spindle
# runs inside the upper-output tube; that tube runs inside the lower-output
# hub; and the lower hub passes through the carrier bore.  Each nominal radial
# gap is at least 0.36 mm before polygon-inradius verification, so the
# audited faceted fit clears the 0.35 mm floor with a small numerical margin.
UPPER_SHAFT_BORE_RADIUS_MM = 2.86
UPPER_SHAFT_OUTER_RADIUS_MM = 5.4
LOWER_SUN_BORE_RADIUS_MM = 5.76
LOWER_HUB_OUTER_RADIUS_MM = 8.4
CARRIER_CENTER_BORE_RADIUS_MM = 8.76
CRADLE_POST_RADIUS_MM = 2.5
CRADLE_BASE_RADIUS_MM = 75.0
CRADLE_BASE_THICKNESS_MM = 5.0
CRADLE_POST_TOP_Z_MM = 32.0
CYLINDER_SEGMENTS = 128

PART_FILE_NAMES = {
    'left_sun': 'left_output_sun_{sun_teeth}t.stl',
    'right_sun': 'right_output_sun_{sun_teeth}t.stl',
    'planet_pair1_lower': 'planet_pinion_pair1_lower_{planet_teeth}t.stl',
    'planet_pair1_upper': 'planet_pinion_pair1_upper_{planet_teeth}t.stl',
    'planet_pair2_lower': 'planet_pinion_pair2_lower_{planet_teeth}t.stl',
    'planet_pair2_upper': 'planet_pinion_pair2_upper_{planet_teeth}t.stl',
    'carrier': 'carrier_frame_ring_drive_{carrier_teeth}t.stl',
    'cradle': 'tabletop_display_cradle.stl',
}


# ---------------------------------------------------------------------------
# Configuration and exact spur-differential kinematics
# ---------------------------------------------------------------------------


def make_config(module_mm=DEFAULT_MODULE_MM,
                backlash_mm=DEFAULT_BACKLASH_TOTAL_MM,
                sun_teeth=DEFAULT_SUN_TEETH,
                planet_teeth=DEFAULT_PLANET_TEETH,
                carrier_teeth=DEFAULT_CARRIER_TEETH):
    """Return a validated parametric configuration dictionary."""
    module_mm = float(module_mm)
    backlash_mm = float(backlash_mm)
    sun_teeth = int(sun_teeth)
    planet_teeth = int(planet_teeth)
    carrier_teeth = int(carrier_teeth)
    if module_mm <= 0.0:
        raise ValueError('module must be positive')
    if backlash_mm < 2.0 * MIN_FDM_CLEARANCE_MM:
        raise ValueError('total tooth backlash must be at least twice the one-sided FDM clearance limit')
    if sun_teeth < 12 or planet_teeth < 10 or carrier_teeth < 24:
        raise ValueError('tooth counts are too small for this printable demonstration gear family')
    if sun_teeth % 2 or planet_teeth % 2:
        raise ValueError('the balanced mirrored layout requires even sun and planet tooth counts')

    sun_pitch = module_mm * sun_teeth / 2.0
    planet_pitch = module_mm * planet_teeth / 2.0
    carrier_pitch = module_mm * carrier_teeth / 2.0
    orbit_radius = sun_pitch + planet_pitch
    if orbit_radius <= planet_pitch:
        raise ValueError('planet pair cannot fit around the sun at this tooth ratio')
    pair_half_angle = math.asin(planet_pitch / orbit_radius)
    pair_center_distance = 2.0 * orbit_radius * math.sin(pair_half_angle)
    if abs(pair_center_distance - 2.0 * planet_pitch) > 1.0e-9:
        raise AssertionError('planet pair chord construction is inconsistent')

    sun_tip = sun_pitch + module_mm
    sun_root = sun_pitch - 1.25 * module_mm
    planet_tip = planet_pitch + module_mm
    planet_root = planet_pitch - 1.25 * module_mm
    carrier_tip = carrier_pitch + module_mm
    carrier_root = carrier_pitch - 1.25 * module_mm

    # The smooth neck passes beside the opposite-tier sun.  Prefer half a
    # millimetre below the planet root, but reduce it if necessary so the
    # wrong-tier radial gap still satisfies the global FDM clearance rule.
    neck_radius = min(
        planet_root - 0.5,
        orbit_radius - sun_tip - MIN_FDM_CLEARANCE_MM,
    )
    if neck_radius <= PINION_BORE_RADIUS_MM + MIN_STRUCTURAL_WALL_MM:
        raise ValueError('pinion neck cannot satisfy both opposite-tier clearance and wall thickness')

    wrong_tier_radial = orbit_radius - sun_tip - neck_radius
    same_pair_wrong_tier = pair_center_distance - planet_tip - neck_radius
    collar_margin = carrier_root - (orbit_radius + PINION_COLLAR_RADIUS_MM)
    if wrong_tier_radial < MIN_FDM_CLEARANCE_MM:
        raise ValueError('opposite-tier sun/pinion neck radial clearance is too small')
    if same_pair_wrong_tier < MIN_FDM_CLEARANCE_MM:
        raise ValueError('active pinion tip is too close to the neighbouring neck')
    if collar_margin < MIN_STRUCTURAL_WALL_MM:
        raise ValueError('carrier ring does not have enough structural stock beyond the pinion collars')
    if UPPER_SHAFT_OUTER_RADIUS_MM - UPPER_SHAFT_BORE_RADIUS_MM < MIN_STRUCTURAL_WALL_MM:
        raise ValueError('upper output shaft tube leaves insufficient structural wall')
    if LOWER_HUB_OUTER_RADIUS_MM - LOWER_SUN_BORE_RADIUS_MM < MIN_STRUCTURAL_WALL_MM:
        raise ValueError('lower output hub leaves insufficient structural wall')
    if LOWER_SUN_BORE_RADIUS_MM - UPPER_SHAFT_OUTER_RADIUS_MM < MIN_FDM_CLEARANCE_MM:
        raise ValueError('nested output shaft radial clearance is too small')
    if CARRIER_CENTER_BORE_RADIUS_MM - LOWER_HUB_OUTER_RADIUS_MM < MIN_FDM_CLEARANCE_MM:
        raise ValueError('carrier bore/lower hub radial clearance is too small')
    if UPPER_SHAFT_BORE_RADIUS_MM - CRADLE_POST_RADIUS_MM < MIN_FDM_CLEARANCE_MM:
        raise ValueError('cradle spindle radial clearance is too small')
    if sun_root - LOWER_SUN_BORE_RADIUS_MM < MIN_STRUCTURAL_WALL_MM:
        raise ValueError('sun gear root leaves insufficient structural wall')
    if carrier_root - CARRIER_CENTER_BORE_RADIUS_MM < MIN_STRUCTURAL_WALL_MM:
        raise ValueError('carrier bore leaves insufficient structural wall')
    if 2.0 * max(CRADLE_BASE_RADIUS_MM, carrier_tip) > min(BED_LIMIT_X_MM, BED_LIMIT_Y_MM):
        raise ValueError('largest part does not fit the print bed')
    taper_radial_run = planet_tip - neck_radius
    if taper_radial_run > PINION_SUPPORT_FREE_TAPER_MM - 0.25:
        raise ValueError('pinion support-free taper is too short for its maximum radial run')
    taper_steepest_deg = math.degrees(math.atan2(taper_radial_run, PINION_SUPPORT_FREE_TAPER_MM))

    return {
        'module_mm': module_mm,
        'backlash_total_mm': backlash_mm,
        'sun_teeth': sun_teeth,
        'planet_teeth': planet_teeth,
        'carrier_teeth': carrier_teeth,
        'pressure_angle_deg': PRESSURE_ANGLE_DEG,
        'sun_pitch_radius_mm': sun_pitch,
        'planet_pitch_radius_mm': planet_pitch,
        'carrier_pitch_radius_mm': carrier_pitch,
        'sun_tip_radius_mm': sun_tip,
        'sun_root_radius_mm': sun_root,
        'planet_tip_radius_mm': planet_tip,
        'planet_root_radius_mm': planet_root,
        'carrier_tip_radius_mm': carrier_tip,
        'carrier_root_radius_mm': carrier_root,
        'orbit_radius_mm': orbit_radius,
        'pair_half_angle_rad': pair_half_angle,
        'pair_half_angle_deg': math.degrees(pair_half_angle),
        'pair_center_distance_mm': pair_center_distance,
        'pinion_neck_radius_mm': neck_radius,
        'pinion_support_free_taper_mm': PINION_SUPPORT_FREE_TAPER_MM,
        'pinion_taper_max_radial_run_mm': taper_radial_run,
        'pinion_taper_steepest_deg': taper_steepest_deg,
        'wrong_tier_radial_clearance_mm': wrong_tier_radial,
        'wrong_tier_neighbour_clearance_mm': same_pair_wrong_tier,
        'carrier_collar_radial_margin_mm': collar_margin,
        'planet_base_angles_rad': [
            -pair_half_angle,
            pair_half_angle,
            math.pi - pair_half_angle,
            math.pi + pair_half_angle,
        ],
    }


def speed_state(mode, input_speed=1.0):
    """Ideal floating-point speed tuple for one of the three teaching modes."""
    x = float(input_speed)
    if mode == 'straight':
        return {'left': x, 'right': x, 'carrier': x}
    if mode == 'right_locked':
        return {'left': 2.0 * x, 'right': 0.0, 'carrier': x}
    if mode == 'counter_rotating':
        return {'left': x, 'right': -x, 'carrier': 0.0}
    raise ValueError('unknown mode: ' + str(mode))


def carrier_average(omega_left, omega_right):
    return 0.5 * (omega_left + omega_right)


# ---------------------------------------------------------------------------
# Involute-inspired planar tooth contours
# ---------------------------------------------------------------------------


def polar(radius, angle):
    return (radius * math.cos(angle), radius * math.sin(angle))


def distance2(a, b):
    dx = a[0] - b[0]
    dy = a[1] - b[1]
    return dx * dx + dy * dy


def rotate_loop(points, angle):
    c = math.cos(angle)
    s = math.sin(angle)
    return [(x * c - y * s, x * s + y * c) for x, y in points]


def wrap_angle(angle):
    return (angle + math.pi) % TAU - math.pi


def wrap_to_pitch(angle, teeth):
    pitch = TAU / teeth
    return (angle + pitch / 2.0) % pitch - pitch / 2.0


def involute(angle):
    return math.tan(angle) - angle


def involute_half_width(radius, teeth, module_mm, backlash_mm):
    """Half angular tooth thickness for a standard external involute flank."""
    pitch_radius = module_mm * teeth / 2.0
    base_radius = pitch_radius * math.cos(PRESSURE_ANGLE)
    ratio = max(-1.0, min(1.0, base_radius / radius))
    pressure_here = math.acos(ratio) if radius >= base_radius else 0.0
    backlash_angle = backlash_mm / (2.0 * module_mm * teeth)
    return (math.pi / (2.0 * teeth) + involute(PRESSURE_ANGLE)
            - involute(pressure_here) - backlash_angle)


def external_gear_contour(teeth, module_mm, backlash_mm,
                          flank_samples=FLANK_SAMPLES,
                          tip_segments=TIP_SEGMENTS,
                          root_segments=ROOT_SEGMENTS):
    """CCW external involute-inspired gear outline as (points, angles, dims)."""
    pitch_radius = module_mm * teeth / 2.0
    base_radius = pitch_radius * math.cos(PRESSURE_ANGLE)
    addendum_radius = pitch_radius + module_mm
    root_radius = pitch_radius - 1.25 * module_mm
    flank_start_radius = max(base_radius, root_radius)
    half_pitch = math.pi / teeth
    phi_root = involute_half_width(flank_start_radius, teeth, module_mm, backlash_mm)
    phi_tip = involute_half_width(addendum_radius, teeth, module_mm, backlash_mm)
    if phi_tip <= 0.0 or phi_root <= phi_tip or phi_root >= half_pitch:
        raise ValueError('invalid external tooth proportions for %d teeth' % teeth)

    points = []
    angles = []

    def add(radius, angle):
        point = polar(radius, angle)
        if points and distance2(point, points[-1]) < EPS * EPS:
            return
        points.append(point)
        angles.append(angle)

    for tooth in range(teeth):
        center = TAU * tooth / teeth
        valley_before = center - half_pitch
        valley_after = center + half_pitch

        add(root_radius, valley_before)
        flank_angle = center - phi_root
        for step in range(1, root_segments + 1):
            fraction = step / float(root_segments)
            add(root_radius, valley_before + (flank_angle - valley_before) * fraction)

        for step in range(1, flank_samples + 1):
            fraction = step / float(flank_samples)
            radius = flank_start_radius + (addendum_radius - flank_start_radius) * fraction
            add(radius, center - involute_half_width(radius, teeth, module_mm, backlash_mm))

        tip_half = involute_half_width(addendum_radius, teeth, module_mm, backlash_mm)
        left_tip_angle = center - tip_half
        for step in range(1, tip_segments + 1):
            fraction = step / float(tip_segments)
            add(addendum_radius, left_tip_angle + 2.0 * tip_half * fraction)

        for step in range(flank_samples - 1, 0, -1):
            fraction = step / float(flank_samples)
            radius = flank_start_radius + (addendum_radius - flank_start_radius) * fraction
            add(radius, center + involute_half_width(radius, teeth, module_mm, backlash_mm))

        add(root_radius, center + phi_root)
        root_return = center + phi_root
        # Intermediate root points only; valley_after is the next tooth's first point.
        for step in range(1, root_segments):
            fraction = step / float(root_segments)
            add(root_radius, root_return + (valley_after - root_return) * fraction)

    if len(points) > 1 and distance2(points[0], points[-1]) < EPS * EPS:
        points.pop()
        angles.pop()
    for index in range(1, len(angles)):
        if not angles[index] > angles[index - 1] - 1.0e-10:
            raise ValueError('external contour angles are not monotonic')

    dimensions = {
        'teeth': teeth,
        'pitch_radius_mm': pitch_radius,
        'pitch_diameter_mm': pitch_radius * 2.0,
        'base_radius_mm': base_radius,
        'tip_radius_mm': addendum_radius,
        'tip_diameter_mm': addendum_radius * 2.0,
        'root_radius_mm': root_radius,
        'root_diameter_mm': root_radius * 2.0,
        'outline_points': len(points),
        'profile': '20 deg involute-inspired flank, symmetrically thinned for printed backlash',
    }
    return points, angles, dimensions


def sun_outline(config):
    return external_gear_contour(config['sun_teeth'], config['module_mm'], config['backlash_total_mm'])


def planet_outline(config):
    return external_gear_contour(config['planet_teeth'], config['module_mm'], config['backlash_total_mm'])


def carrier_outline(config):
    return external_gear_contour(config['carrier_teeth'], config['module_mm'], config['backlash_total_mm'])


# ---------------------------------------------------------------------------
# Directed, closed triangle-mesh construction
# ---------------------------------------------------------------------------


def subtract3(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def cross3(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def normal_for(a, b, c):
    normal = cross3(subtract3(b, a), subtract3(c, a))
    length = math.sqrt(normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2])
    if length <= EPS:
        raise ValueError('zero-length triangle normal')
    return (normal[0] / length, normal[1] / length, normal[2] / length)


def add_triangle(triangles, a, b, c):
    normal_for(a, b, c)
    triangles.append((a, b, c))


def point3(point, z):
    return (point[0], point[1], z)


def add_annular_strip(triangles, inner_loop, outer_loop, z, normal_up=True):
    """Triangulate an angularly aligned annular strip in a horizontal plane."""
    if len(inner_loop) != len(outer_loop):
        raise ValueError('annular strip loops must have matching angular samples')
    for index in range(len(inner_loop)):
        following = (index + 1) % len(inner_loop)
        inner_i = point3(inner_loop[index], z)
        inner_j = point3(inner_loop[following], z)
        outer_i = point3(outer_loop[index], z)
        outer_j = point3(outer_loop[following], z)
        if normal_up:
            add_triangle(triangles, inner_i, outer_i, outer_j)
            add_triangle(triangles, inner_i, outer_j, inner_j)
        else:
            add_triangle(triangles, inner_i, outer_j, outer_i)
            add_triangle(triangles, inner_i, inner_j, outer_j)


def add_outer_wall(triangles, loop, z_bottom, z_top):
    for index in range(len(loop)):
        following = (index + 1) % len(loop)
        bottom_i = point3(loop[index], z_bottom)
        bottom_j = point3(loop[following], z_bottom)
        top_i = point3(loop[index], z_top)
        top_j = point3(loop[following], z_top)
        add_triangle(triangles, bottom_i, bottom_j, top_j)
        add_triangle(triangles, bottom_i, top_j, top_i)


def add_inner_wall(triangles, loop, z_bottom, z_top):
    """Wall facing inward toward the empty cylindrical bore."""
    for index in range(len(loop)):
        following = (index + 1) % len(loop)
        bottom_i = point3(loop[index], z_bottom)
        bottom_j = point3(loop[following], z_bottom)
        top_i = point3(loop[index], z_top)
        top_j = point3(loop[following], z_top)
        add_triangle(triangles, bottom_i, top_j, bottom_j)
        add_triangle(triangles, bottom_i, top_i, top_j)


def add_disk_cap(triangles, radius, z, normal_up=True, segments=192):
    """Triangulate a horizontal solid disk cap with one center vertex."""
    center = (0.0, 0.0, z)
    loop = [polar(radius, TAU * index / segments) for index in range(segments)]
    for index in range(segments):
        following = (index + 1) % segments
        perimeter_i = point3(loop[index], z)
        perimeter_j = point3(loop[following], z)
        if normal_up:
            add_triangle(triangles, center, perimeter_i, perimeter_j)
        else:
            add_triangle(triangles, center, perimeter_j, perimeter_i)


def circle_loop(radius, segments):
    return [polar(radius, TAU * index / segments) for index in range(segments)]


def signed_area2(loop):
    return sum(
        loop[index][0] * loop[(index + 1) % len(loop)][1]
        - loop[(index + 1) % len(loop)][0] * loop[index][1]
        for index in range(len(loop))
    ) / 2.0


def centered_circle_loop(center, radius, segments, ccw=True, start_angle=0.0):
    sign = 1.0 if ccw else -1.0
    result = []
    for index in range(segments):
        angle = start_angle + sign * TAU * index / segments
        result.append((center[0] + radius * math.cos(angle),
                       center[1] + radius * math.sin(angle)))
    return result


def compensated_centered_circle_loop(center, ideal_radius, segments, ccw=True, start_angle=0.0):
    """Regular faceted bore loop whose side flats are tangent to ideal_radius."""
    construction_radius = ideal_radius / math.cos(math.pi / segments)
    return centered_circle_loop(center, construction_radius, segments, ccw=ccw, start_angle=start_angle)


def angular_difference(a, b):
    return (a - b + math.pi) % TAU - math.pi


def rotate_list(values, index):
    return values[index:] + values[:index]


def bridge_polygon_radial(outer, hole_specs):
    """Bridge radially separated holes into one weakly simple CCW polygon.

    This specialized hole bridge is valid for the carrier layout: every hole
    is interior, and the radial ray at its carrier angle reaches the outer
    star-shaped gear boundary without crossing another hole.  Existing nearby
    boundary vertices are used so the triangulation contains no infinitesimal
    ray-intersection slivers.
    """
    events = []
    for spec in hole_specs:
        outer_index = min(
            range(len(outer)),
            key=lambda i: abs(angular_difference(math.atan2(outer[i][1], outer[i][0]), spec['angle'])),
        )
        ideal = (spec['center'][0] + spec['radius'] * math.cos(spec['angle']),
                 spec['center'][1] + spec['radius'] * math.sin(spec['angle']))
        hole_index = min(
            range(len(spec['loop'])),
            key=lambda i: (spec['loop'][i][0] - ideal[0]) ** 2 + (spec['loop'][i][1] - ideal[1]) ** 2,
        )
        events.append(dict(spec, outer_index=outer_index, hole_index=hole_index))

    by_outer = {}
    for event in events:
        by_outer.setdefault(event['outer_index'], []).append(event)
    for grouped in by_outer.values():
        grouped.sort(key=lambda event: event['angle'])

    polygon = []
    for index, outer_point in enumerate(outer):
        polygon.append(outer_point)
        for event in by_outer.get(index, ()):
            hole = rotate_list(event['loop'], event['hole_index'])
            polygon.extend(hole)
            polygon.append(hole[0])
            polygon.append(outer_point)
    return polygon


def orient_triangle2(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def point_strictly_in_triangle(p, a, b, c):
    eps = 1.0e-11
    return (orient_triangle2(a, b, p) > eps
            and orient_triangle2(b, c, p) > eps
            and orient_triangle2(c, a, p) > eps)


def triangulate_simple_polygon(polygon):
    """Deterministic ear-clipping triangulation of a CCW simple polygon."""
    if signed_area2(polygon) <= 0.0:
        raise ValueError('ear clipping requires a positive-area CCW polygon')
    indices = list(range(len(polygon)))
    triangles = []
    guard = 0
    while len(indices) > 3:
        guard += 1
        if guard > len(polygon) * len(polygon) * 2:
            raise AssertionError('ear clipping iteration guard exceeded')
        count = len(indices)
        clipped = False
        for position in range(count):
            ia = indices[(position - 1) % count]
            ib = indices[position]
            ic = indices[(position + 1) % count]
            a, b, c = polygon[ia], polygon[ib], polygon[ic]
            if orient_triangle2(a, b, c) <= 1.0e-11:
                continue
            clear = True
            for other in indices:
                if other in (ia, ib, ic):
                    continue
                if point_strictly_in_triangle(polygon[other], a, b, c):
                    clear = False
                    break
            if clear:
                triangles.append((a, b, c))
                del indices[position]
                clipped = True
                break
        if not clipped:
            raise AssertionError('no ear found while triangulating carrier horizontal surface')
    triangles.append(tuple(polygon[index] for index in indices))
    return [triangle for triangle in triangles if abs(signed_area2(triangle)) > 1.0e-12]


def add_triangulated_horizontal_surface(triangles, planar_triangles, z, normal_up):
    for a, b, c in planar_triangles:
        aa = (a[0], a[1], z)
        bb = (b[0], b[1], z)
        cc = (c[0], c[1], z)
        if normal_up:
            add_triangle(triangles, aa, bb, cc)
        else:
            add_triangle(triangles, aa, cc, bb)


def add_centered_disk_cap(triangles, center, radius, z, normal_up, segments):
    loop = centered_circle_loop(center, radius, segments, ccw=True)
    center3 = (center[0], center[1], z)
    for index in range(segments):
        following = (index + 1) % segments
        perimeter_i = point3(loop[index], z)
        perimeter_j = point3(loop[following], z)
        if normal_up:
            add_triangle(triangles, center3, perimeter_i, perimeter_j)
        else:
            add_triangle(triangles, center3, perimeter_j, perimeter_i)


def polar_annulus_mesh(inner_loop, outer_loop, z_bottom, z_top):
    """Closed annular prism over angularly matched polar loops."""
    if len(inner_loop) != len(outer_loop):
        raise ValueError('annular prism loops must have matching angular samples')
    triangles = []
    add_annular_strip(triangles, inner_loop, outer_loop, z_top, normal_up=True)
    add_annular_strip(triangles, inner_loop, outer_loop, z_bottom, normal_up=False)
    add_outer_wall(triangles, outer_loop, z_bottom, z_top)
    add_inner_wall(triangles, inner_loop, z_bottom, z_top)
    return triangles


def loop_radius_at_angles(radius, angles):
    return [polar(radius, angle) for angle in angles]


def circular_inradius_scale(angles):
    """Scale factor making the worst chord of a same-radius angular loop exact.

    Vertices in the fabricated faceted bore sit on the scaled construction
    circle, while the chord flats are tangent to the ideal radius.  The angle
    lists are monotonic but not uniformly spaced because they are shared with
    the exact gear outlines.
    """
    if len(angles) < 3:
        raise ValueError('a circular faceted loop needs at least three angles')
    steps = [angles[index + 1] - angles[index] for index in range(len(angles) - 1)]
    steps.append(angles[0] + TAU - angles[-1])
    max_step = max(steps)
    if min(steps) <= 0.0 or max_step >= math.pi:
        raise ValueError('angular loop is not monotonic or is too sparse for inradius compensation')
    return 1.0 / math.cos(max_step / 2.0)


def compensated_loop_radius_at_angles(ideal_radius, angles):
    """Faceted bore loop whose minimum inradius equals ideal_radius."""
    return loop_radius_at_angles(ideal_radius * circular_inradius_scale(angles), angles)


def loop_min_max_radius(loop):
    radii = [math.hypot(x, y) for x, y in loop]
    return min(radii), max(radii)


def polar_angle(point):
    return math.atan2(point[1], point[0])


def loops_share_angles(inner_loop, outer_loop, tolerance=1.0e-9):
    """True when two loops sample the same polar angles, vertex by vertex."""
    if len(inner_loop) != len(outer_loop):
        return False
    for inner, outer in zip(inner_loop, outer_loop):
        if abs(angular_difference(polar_angle(inner), polar_angle(outer))) > tolerance:
            return False
    return True


def annulus_triangles(inner_loop, outer_loop):
    """Triangles that fill the planar ring between two concentric CCW loops.

    The inner loop must be convex and the outer loop star-shaped about the
    origin, with every inner vertex strictly inside the outer loop.  The two
    loops may sample different angles.  Each inner vertex is joined to the
    last outer vertex at or behind its polar angle.  That spoke stays inside
    the ring, because the inner vertex then lies in the triangle spanned by
    the origin and the two ends of that outer edge.  The spokes split the ring
    into simple polygons, and each one is triangulated by ear clipping.
    Nothing is paired by list index, so a gear outline rotated relative to the
    loop under it cannot fold a triangle back over its neighbour.
    """
    inner_count = len(inner_loop)
    outer_count = len(outer_loop)
    if inner_count < 3 or outer_count < 3:
        raise ValueError('a ring needs at least three vertices on each loop')
    outer_order = sorted(range(outer_count), key=lambda index: polar_angle(outer_loop[index]))
    sorted_angles = [polar_angle(outer_loop[index]) for index in outer_order]
    # Three turns keep "the last vertex at or behind this angle" defined
    # across the +/-180 degree branch cut of atan2.
    angles = [angle - TAU for angle in sorted_angles] + sorted_angles + [angle + TAU for angle in sorted_angles]
    triangles = []
    for index in range(inner_count):
        low = polar_angle(inner_loop[index])
        following = (index + 1) % inner_count
        high = polar_angle(inner_loop[following])
        if high <= low:
            high += TAU
        position = bisect.bisect_right(angles, low + 1.0e-15) - 1
        chain = []
        while position < len(angles) and angles[position] <= high + 1.0e-15 and len(chain) < outer_count:
            chain.append(outer_loop[outer_order[position % outer_count]])
            position += 1
        if not chain:
            raise AssertionError('a ring sector has no outer vertex')
        # The ring is outside the inner loop and inside the outer one, so the
        # sector walks the inner loop backwards and the outer loop forwards.
        sector = [inner_loop[following], inner_loop[index]] + chain
        triangles.extend(triangulate_simple_polygon(sector))
    return triangles


def add_shoulder_strip(triangles, inner_loop, outer_loop, z, normal_up):
    """Add the horizontal ring between two loops as one non-overlapping surface.

    Loops that share their angular samples keep the vertex-paired strip.  Any
    other pair, such as a rotated gear outline over a circular neck, is split
    by spokes and ear clipped.  Either way the triangles must cover exactly
    the area between the two loops, which fails for a folded or gapped strip.
    """
    if loops_share_angles(inner_loop, outer_loop):
        planar = []
        for index in range(len(inner_loop)):
            following = (index + 1) % len(inner_loop)
            planar.append((inner_loop[index], outer_loop[index], outer_loop[following]))
            planar.append((inner_loop[index], outer_loop[following], inner_loop[following]))
    else:
        planar = annulus_triangles(inner_loop, outer_loop)
    covered = sum(abs(orient_triangle2(*triangle)) for triangle in planar) / 2.0
    expected = abs(signed_area2(outer_loop)) - abs(signed_area2(inner_loop))
    if abs(covered - expected) > 1.0e-9 * max(expected, 1.0):
        raise AssertionError(
            'a shoulder strip covers %.12g mm2 but the area between its loops is %.12g mm2' % (covered, expected)
        )
    add_triangulated_horizontal_surface(triangles, planar, z, normal_up)


def stepped_annular_mesh(sections, bore_radius_mm, angles):
    """Closed bore-through stepped solid with concentric section loops.

    sections is a bottom-to-top list of (z_bottom, z_top, outer_loop).  At each
    transition one section must strictly contain the other radially, which is
    true for the gear/neck sections used here.  A section loop may be rotated
    relative to its neighbours.  The horizontal shoulder strip is generated
    rather than hidden, so the result is one continuous manifold.
    """
    if len(sections) < 2:
        raise ValueError('stepped mesh requires at least two sections')
    triangles = []
    bore_loop = compensated_loop_radius_at_angles(bore_radius_mm, angles)
    z_min = sections[0][0]
    z_max = sections[-1][1]

    add_annular_strip(triangles, bore_loop, sections[0][2], z_min, normal_up=False)
    add_inner_wall(triangles, bore_loop, z_min, z_max)

    for section_index, (z_bottom, z_top, loop) in enumerate(sections):
        if z_top <= z_bottom:
            raise ValueError('section z ranges must be positive')
        add_outer_wall(triangles, loop, z_bottom, z_top)
        if section_index + 1 >= len(sections):
            continue
        next_bottom, _next_top, next_loop = sections[section_index + 1]
        if abs(next_bottom - z_top) > 1.0e-9:
            raise ValueError('stepped sections must be contiguous')
        current_min, current_max = loop_min_max_radius(loop)
        next_min, next_max = loop_min_max_radius(next_loop)
        if current_min > next_max + EPS:
            # Large gear below, smaller neck above: exposed top shoulder.
            add_shoulder_strip(triangles, next_loop, loop, z_top, normal_up=True)
        elif next_min > current_max + EPS:
            # Smaller neck below, large gear above: exposed underside shoulder.
            add_shoulder_strip(triangles, loop, next_loop, z_top, normal_up=False)
        else:
            raise ValueError('stepped sections are not radially nested')

    add_annular_strip(triangles, bore_loop, sections[-1][2], z_max, normal_up=True)
    return triangles


def same_loop_coordinates(first_loop, second_loop):
    return len(first_loop) == len(second_loop) and all(first == second for first, second in zip(first_loop, second_loop))


def add_transition_wall(triangles, bottom_loop, top_loop, z_bottom, z_top):
    """Add a ruled outer wall between angularly aligned bottom and top loops."""
    if len(bottom_loop) != len(top_loop):
        raise ValueError('transition loops must have matching angular samples')
    if not loops_share_angles(bottom_loop, top_loop):
        raise ValueError('transition loops must be angularly aligned to remain support-free')
    for index in range(len(bottom_loop)):
        following = (index + 1) % len(bottom_loop)
        bottom_i = point3(bottom_loop[index], z_bottom)
        bottom_j = point3(bottom_loop[following], z_bottom)
        top_i = point3(top_loop[index], z_top)
        top_j = point3(top_loop[following], z_top)
        add_triangle(triangles, bottom_i, bottom_j, top_j)
        add_triangle(triangles, bottom_i, top_j, top_i)


def profiled_annular_mesh(segments, bore_radius_mm, angles):
    """Closed bore-through solid from bottom/top loop pairs at each z segment."""
    if len(segments) < 2:
        raise ValueError('profiled mesh requires at least two segments')
    triangles = []
    bore_loop = compensated_loop_radius_at_angles(bore_radius_mm, angles)
    z_min = segments[0][0]
    z_max = segments[-1][1]

    add_annular_strip(triangles, bore_loop, segments[0][2], z_min, normal_up=False)
    add_inner_wall(triangles, bore_loop, z_min, z_max)

    for segment_index, (z_bottom, z_top, bottom_loop, top_loop) in enumerate(segments):
        if z_top <= z_bottom:
            raise ValueError('segment z ranges must be positive')
        add_transition_wall(triangles, bottom_loop, top_loop, z_bottom, z_top)
        if segment_index + 1 >= len(segments):
            continue
        next_bottom, _next_top, next_bottom_loop, _next_top_loop = segments[segment_index + 1]
        if abs(next_bottom - z_top) > 1.0e-9:
            raise ValueError('profiled segments must be contiguous')
        if same_loop_coordinates(top_loop, next_bottom_loop):
            continue
        current_min, current_max = loop_min_max_radius(top_loop)
        next_min, next_max = loop_min_max_radius(next_bottom_loop)
        if current_min > next_max + EPS:
            add_shoulder_strip(triangles, next_bottom_loop, top_loop, z_top, normal_up=True)
        elif next_min > current_max + EPS:
            add_shoulder_strip(triangles, top_loop, next_bottom_loop, z_top, normal_up=False)
        else:
            raise ValueError('abrupt profiled transitions must be radially nested')

    add_annular_strip(triangles, bore_loop, segments[-1][3], z_max, normal_up=True)
    return triangles


def convex_prism_mesh(loop, z_bottom, z_top):
    """Closed vertical prism over a convex CCW planar loop."""
    if len(loop) < 3:
        raise ValueError('convex prism requires at least three boundary points')
    triangles = []
    cx = sum(point[0] for point in loop) / len(loop)
    cy = sum(point[1] for point in loop) / len(loop)
    top_center = (cx, cy, z_top)
    bottom_center = (cx, cy, z_bottom)
    for index in range(len(loop)):
        following = (index + 1) % len(loop)
        add_triangle(triangles, top_center, point3(loop[index], z_top), point3(loop[following], z_top))
        add_triangle(triangles, bottom_center, point3(loop[following], z_bottom), point3(loop[index], z_bottom))
        add_triangle(triangles, point3(loop[index], z_bottom), point3(loop[following], z_bottom), point3(loop[following], z_top))
        add_triangle(triangles, point3(loop[index], z_bottom), point3(loop[following], z_top), point3(loop[index], z_top))
    return triangles


def cylinder_mesh(radius, z_bottom, z_top, center=(0.0, 0.0), segments=CYLINDER_SEGMENTS):
    if radius <= 0.0 or z_top <= z_bottom or segments < 12:
        raise ValueError('invalid cylinder dimensions')
    loop = []
    for index in range(segments):
        angle = TAU * index / segments
        loop.append((center[0] + radius * math.cos(angle),
                     center[1] + radius * math.sin(angle)))
    return convex_prism_mesh(loop, z_bottom, z_top)


def mesh_volume(triangles):
    volume = 0.0
    for a, b, c in triangles:
        volume += (a[0] * (b[1] * c[2] - b[2] * c[1])
                   - a[1] * (b[0] * c[2] - b[2] * c[0])
                   + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6.0
    return volume


def mesh_bounds(triangles):
    xs = []
    ys = []
    zs = []
    for triangle in triangles:
        for vertex in triangle:
            xs.append(vertex[0])
            ys.append(vertex[1])
            zs.append(vertex[2])
    return {
        'min_x_mm': min(xs), 'max_x_mm': max(xs),
        'min_y_mm': min(ys), 'max_y_mm': max(ys),
        'min_z_mm': min(zs), 'max_z_mm': max(zs),
        'span_x_mm': max(xs) - min(xs),
        'span_y_mm': max(ys) - min(ys),
        'span_z_mm': max(zs) - min(zs),
    }


def triangle_area3(a, b, c):
    normal = cross3(subtract3(b, a), subtract3(c, a))
    return 0.5 * math.sqrt(normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2])


def downward_horizontal_surface_areas(triangles, z_tolerance=1.0e-9):
    """Measure downward horizontal area split into bed contact and overhang."""
    bed_contact = 0.0
    unsupported = 0.0
    for a, b, c in triangles:
        normal = normal_for(a, b, c)
        if normal[2] > -0.999999 or abs(normal[0]) > 1.0e-6 or abs(normal[1]) > 1.0e-6:
            continue
        z_values = (a[2], b[2], c[2])
        if max(z_values) - min(z_values) > z_tolerance:
            continue
        z_level = sum(z_values) / 3.0
        area = triangle_area3(a, b, c)
        if abs(z_level) <= z_tolerance:
            bed_contact += area
        elif z_level > z_tolerance:
            unsupported += area
    return {
        'bed_contact_mm2': bed_contact,
        'unsupported_horizontal_mm2': unsupported,
    }


def binary_stl_float(value):
    return struct.unpack('<f', struct.pack('<f', value))[0]


def binary_stl_quantized_triangles(triangles):
    return [
        tuple(tuple(binary_stl_float(component) for component in vertex) for vertex in triangle)
        for triangle in triangles
    ]


def watertight_edge_report(triangles):
    """Pair edges on exact vertex tuples, with no rounding or welding."""
    counts = {}
    for a, b, c in triangles:
        for first, second in ((a, b), (b, c), (c, a)):
            edge = (first, second) if first <= second else (second, first)
            counts[edge] = counts.get(edge, 0) + 1
    bad = [edge for edge, count in counts.items() if count != 2]
    return {'edges': len(counts), 'bad_edges': len(bad), 'bad_examples': bad[:4]}


def validate_closed_positive_mesh(name, triangles):
    # Edges are paired twice: on the computed coordinates and on the float32
    # values the binary file stores. Neither pass rounds, so a seam that would
    # only close after vertex welding fails here instead of in the file.
    for label, candidate in (('computed', triangles), ('stored float32', binary_stl_quantized_triangles(triangles))):
        report = watertight_edge_report(candidate)
        if report['bad_edges']:
            raise AssertionError('%s has %d non-manifold edges on its %s coordinates: %r' % (
                name, report['bad_edges'], label, report['bad_examples']))
        degenerate = sum(1 for triangle in candidate if triangle_area3(*triangle) <= 0.0)
        if degenerate:
            raise AssertionError('%s has %d degenerate triangles on its %s coordinates' % (name, degenerate, label))
    volume = mesh_volume(triangles)
    if volume <= 0.0:
        raise AssertionError('%s has non-positive signed volume %.12g' % (name, volume))
    bounds = mesh_bounds(triangles)
    if bounds['min_z_mm'] < -1.0e-9:
        raise AssertionError('%s extends below the print bed' % name)
    if bounds['span_x_mm'] > BED_LIMIT_X_MM + 1.0e-9 or bounds['span_y_mm'] > BED_LIMIT_Y_MM + 1.0e-9:
        raise AssertionError('%s exceeds the 180 x 180 mm bed envelope: %r' % (name, bounds))
    return {'volume_mm3': volume, 'bounds': bounds, 'edge_count': report['edges']}


def print_orientation_report(triangles, overhang_limit_deg=45.0):
    """Bed contact and overhang tilt measured on the stored float32 triangles.

    A triangle is downward facing when its outward normal has a negative z
    component. Its tilt from the vertical wall is atan2(-nz, hypot(nx, ny)),
    so a vertical wall is 0 deg and a flat ceiling 90 deg. Downward-facing
    area on z = 0 is bed contact; above the bed it is overhang.
    """
    limit = math.radians(overhang_limit_deg) + 1.0e-9
    bed_contact = 0.0
    overhang = 0.0
    steepest = 0.0
    flat_overhang_only = True
    for a, b, c in binary_stl_quantized_triangles(triangles):
        normal = cross3(subtract3(b, a), subtract3(c, a))
        length = math.sqrt(normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2])
        if length == 0.0 or normal[2] >= 0.0:
            continue
        area = 0.5 * length
        if a[2] == 0.0 and b[2] == 0.0 and c[2] == 0.0:
            bed_contact += area
            continue
        tilt = math.atan2(-normal[2], math.hypot(normal[0], normal[1]))
        steepest = max(steepest, tilt)
        if tilt > limit:
            overhang += area
            if tilt < math.radians(89.9):
                flat_overhang_only = False
    return {
        'bed_contact_area_mm2': bed_contact,
        'overhang_beyond_45_deg_mm2': overhang,
        'overhang_beyond_45_deg_is_flat_shoulders_only': flat_overhang_only,
        'steepest_overhang_deg': math.degrees(steepest),
        'overlapping_flat_area_mm2': folded_flat_area(triangles),
    }


def folded_flat_area(triangles, z_tolerance=1.0e-9):
    """Flat area at levels where horizontal faces point both up and down.

    Each horizontal level of these stepped parts is a single shoulder, so it
    faces one way.  A triangle folded back over its neighbour adds wrong-way
    area at that level, so the smaller of the two directions is the area the
    surface overlaps itself by.  Measured on the stored float32 coordinates;
    the bed face is excluded.
    """
    levels = {}
    for a, b, c in binary_stl_quantized_triangles(triangles):
        if abs(a[2] - b[2]) > z_tolerance or abs(b[2] - c[2]) > z_tolerance:
            continue
        if abs(a[2]) <= z_tolerance:
            continue
        normal = normal_for(a, b, c)
        if abs(normal[2]) < 0.999999:
            continue
        level = levels.setdefault(a[2], [0.0, 0.0])
        level[0 if normal[2] < 0.0 else 1] += triangle_area3(a, b, c)
    return sum(min(down, up) for down, up in levels.values())


# ---------------------------------------------------------------------------
# Mesh phasing and printable part construction
# ---------------------------------------------------------------------------


def mesh_reference_phases(config):
    """Compute the nominal timed mesh phases at carrier angle zero.

    Main pinion teeth are phased to the output sun they serve.  The central
    bridge gear of each stepped pinion is rotated by a small fixed timing angle
    in the printed solid, which centers the pinion-pinion mesh without hardware
    or assembly adjustment.  Values are reduced modulo one planet tooth pitch.
    """
    beta_lower = -config['pair_half_angle_rad']
    beta_upper = config['pair_half_angle_rad']
    orbit = config['orbit_radius_mm']
    lower_center = (orbit * math.cos(beta_lower), orbit * math.sin(beta_lower))
    upper_center = (orbit * math.cos(beta_upper), orbit * math.sin(beta_upper))
    pair_direction = math.atan2(upper_center[1] - lower_center[1],
                                upper_center[0] - lower_center[0])
    zp = config['planet_teeth']

    left_sun_phase = beta_lower
    right_sun_phase = beta_upper
    lower_main_phase = beta_lower + math.pi - math.pi / zp
    upper_main_phase = beta_upper + math.pi - math.pi / zp

    lower_delta_raw = pair_direction - lower_main_phase
    upper_delta_raw = (pair_direction + math.pi - math.pi / zp) - upper_main_phase
    lower_delta = wrap_to_pitch(lower_delta_raw, zp)
    upper_delta = wrap_to_pitch(upper_delta_raw, zp)

    return {
        'left_sun_phase_rad': left_sun_phase,
        'right_sun_phase_rad': right_sun_phase,
        'lower_main_phase_rad': lower_main_phase,
        'upper_main_phase_rad': upper_main_phase,
        'pair_direction_rad': pair_direction,
        'lower_bridge_timing_offset_rad': lower_delta,
        'upper_bridge_timing_offset_rad': upper_delta,
        'lower_bridge_timing_offset_deg': math.degrees(lower_delta),
        'upper_bridge_timing_offset_deg': math.degrees(upper_delta),
        'lower_bridge_timing_offset_unreduced_deg': math.degrees(lower_delta_raw),
        'upper_bridge_timing_offset_unreduced_deg': math.degrees(upper_delta_raw),
    }


def build_sun_mesh(config, side):
    """Build one coaxial output sun with its integral printed shaft/hub.

    The print orientation is gear-side-down rather than assembly-side-down.
    The broad gear annulus therefore contacts the bed, and the hollow hub or
    shaft grows upward from the gear.  In the assembly the lower sun has a
    hollow hub extending down through the carrier bore, while the upper sun
    has a narrower hollow shaft passing through that lower hub and around the
    fixed cradle spindle.  Assembly z values remain metadata only; the STL is
    a separate print orientation with z=0 at the bed.
    """
    outer, angles, dimensions = sun_outline(config)
    if side == 'left':
        bore_radius = LOWER_SUN_BORE_RADIUS_MM
        stem_outer = loop_radius_at_angles(LOWER_HUB_OUTER_RADIUS_MM, angles)
        total_height = LOWER_SUN_TOP_Z_MM
        stem_name = 'hollow lower output hub'
    elif side == 'right':
        bore_radius = UPPER_SHAFT_BORE_RADIUS_MM
        stem_outer = loop_radius_at_angles(UPPER_SHAFT_OUTER_RADIUS_MM, angles)
        total_height = UPPER_SUN_TOP_Z_MM
        stem_name = 'hollow upper output shaft'
    else:
        raise ValueError('sun side must be left or right')
    sections = [
        (0.0, SUN_GEAR_THICKNESS_MM, outer),
        (SUN_GEAR_THICKNESS_MM, total_height, stem_outer),
    ]
    triangles = stepped_annular_mesh(sections, bore_radius, angles)
    ideal_orientation_areas = downward_horizontal_surface_areas(triangles)
    orientation_areas = downward_horizontal_surface_areas(binary_stl_quantized_triangles(triangles))
    if ideal_orientation_areas['unsupported_horizontal_mm2'] != 0.0:
        raise AssertionError('%s sun has unsupported horizontal overhang area %.12g mm^2' % (
            side, ideal_orientation_areas['unsupported_horizontal_mm2']))
    if orientation_areas['unsupported_horizontal_mm2'] != 0.0:
        raise AssertionError('%s sun exports unsupported horizontal overhang area %.12g mm^2' % (
            side, orientation_areas['unsupported_horizontal_mm2']))
    if orientation_areas['bed_contact_mm2'] <= 0.0:
        raise AssertionError('%s sun has no bed-contact surface in print orientation' % side)
    return triangles, {
        'dimensions': dimensions,
        'gear_thickness_mm': SUN_GEAR_THICKNESS_MM,
        'print_height_mm': sections[-1][1],
        'output_side': side,
        'stem': stem_name,
        'stem_outer_radius_mm': LOWER_HUB_OUTER_RADIUS_MM if side == 'left' else UPPER_SHAFT_OUTER_RADIUS_MM,
        'through_bore_nominal_radius_mm': bore_radius,
        'through_bore_nominal_diameter_mm': bore_radius * 2.0,
        'active_gear_z_bottom_mm': LOWER_SUN_BOTTOM_Z_MM if side == 'left' else UPPER_SUN_BOTTOM_Z_MM,
        'active_gear_z_top_mm': LOWER_SUN_TOP_Z_MM if side == 'left' else UPPER_SUN_TOP_Z_MM,
        'print_orientation': 'gear-side-down with the broad gear annulus on the bed and the shaft or hub upward',
        'support_required': False,
        'bed_contact_area_mm2': orientation_areas['bed_contact_mm2'],
        'unsupported_horizontal_overhang_area_mm2': orientation_areas['unsupported_horizontal_mm2'],
    }


def pinion_sections(kind, config):
    phases = mesh_reference_phases(config)
    if kind == 'lower':
        bridge_offset = phases['lower_bridge_timing_offset_rad']
    elif kind == 'upper':
        bridge_offset = phases['upper_bridge_timing_offset_rad']
    else:
        raise ValueError('pinion kind must be lower or upper')

    base_gear, base_angles, dimensions = planet_outline(config)
    bridge_gear = rotate_loop(base_gear, bridge_offset)
    neck = loop_radius_at_angles(config['pinion_neck_radius_mm'], base_angles)
    bridge_aligned_neck = rotate_loop(neck, bridge_offset)

    # Print coordinates put the assembly bottom of the pinion at z=0.
    lower_sun_end = SUN_GEAR_THICKNESS_MM
    bridge_start = BRIDGE_BOTTOM_Z_MM - PINION_BOTTOM_Z_MM
    bridge_end = BRIDGE_TOP_Z_MM - PINION_BOTTOM_Z_MM
    upper_sun_start = UPPER_SUN_BOTTOM_Z_MM - PINION_BOTTOM_Z_MM
    total_height = PINION_PRINT_HEIGHT_MM

    if kind == 'lower':
        sections = [
            (0.0, lower_sun_end, base_gear, base_gear),
            (lower_sun_end, bridge_start, bridge_aligned_neck, bridge_gear),
            (bridge_start, bridge_end, bridge_gear, bridge_gear),
            (bridge_end, total_height, bridge_aligned_neck, bridge_aligned_neck),
        ]
    else:
        sections = [
            (0.0, lower_sun_end, bridge_aligned_neck, bridge_aligned_neck),
            (lower_sun_end, bridge_start, bridge_aligned_neck, bridge_gear),
            (bridge_start, bridge_end, bridge_gear, bridge_gear),
            (bridge_end, upper_sun_start, neck, base_gear),
            (upper_sun_start, total_height, base_gear, base_gear),
        ]
    return sections, base_angles, dimensions, bridge_offset


def build_pinion_mesh(kind, config):
    sections, angles, dimensions, bridge_offset = pinion_sections(kind, config)
    triangles = profiled_annular_mesh(sections, PINION_BORE_RADIUS_MM, angles)
    return triangles, {
        'dimensions': dimensions,
        'kind': kind,
        'print_height_mm': PINION_PRINT_HEIGHT_MM,
        'bridge_timing_offset_rad': bridge_offset,
        'bridge_timing_offset_deg': math.degrees(bridge_offset),
        'neck_radius_mm': config['pinion_neck_radius_mm'],
        'support_free_taper_mm': config['pinion_support_free_taper_mm'],
        'taper_max_radial_run_mm': config['pinion_taper_max_radial_run_mm'],
        'taper_steepest_deg': config['pinion_taper_steepest_deg'],
        'bore_nominal_radius_mm': PINION_BORE_RADIUS_MM,
        'bore_nominal_diameter_mm': PINION_BORE_RADIUS_MM * 2.0,
        'active_lower_tier': kind == 'lower',
        'active_upper_tier': kind == 'upper',
        'section_count': len(sections),
    }


def build_carrier_mesh(config):
    """Build the carrier as one exact vertical-heightfield manifold.

    The plate top is a true annulus minus four collar footprints.  Collar and
    post walls begin exactly at those footprint boundaries, so there are no
    embedded intersecting shells or hidden internal surfaces.  The horizontal
    plate surfaces are triangulated by deterministic ear clipping after radial
    hole bridging; the same boundary loops are reused by the vertical walls.
    """
    outer, _angles, dimensions = carrier_outline(config)
    hole_segments = 64
    post_centers = [
        (config['orbit_radius_mm'] * math.cos(angle),
         config['orbit_radius_mm'] * math.sin(angle))
        for angle in config['planet_base_angles_rad']
    ]

    # Each hole is one vertex list shared by its flat face and its wall. The
    # clockwise copy used for face triangulation is that same list reversed,
    # so face edges and wall edges meet on identical coordinates. Two loops
    # built separately from trigonometric functions differ in their last bits
    # and left open edges in the stored float32 file.
    center_loop_ccw = compensated_centered_circle_loop(
        (0.0, 0.0), CARRIER_CENTER_BORE_RADIUS_MM, hole_segments, ccw=True
    )
    center_spec = {
        'center': (0.0, 0.0),
        'radius': CARRIER_CENTER_BORE_RADIUS_MM,
        'angle': math.pi / 2.0,
        'loop': list(reversed(center_loop_ccw)),
    }

    # Bottom face: plate annulus with only the central bore.
    bottom_polygon = bridge_polygon_radial(outer, [dict(center_spec)])
    bottom_triangles = triangulate_simple_polygon(bottom_polygon)

    # Top face: plate annulus minus the four collar footprints.  The collar
    # walls consume exactly those boundaries, producing a closed union surface.
    collar_specs = []
    collar_loops = []
    post_loops = []
    for center, angle in zip(post_centers, config['planet_base_angles_rad']):
        collar_ccw = centered_circle_loop(center, PINION_COLLAR_RADIUS_MM, hole_segments, ccw=True)
        post_ccw = centered_circle_loop(center, PINION_POST_RADIUS_MM, hole_segments, ccw=True)
        collar_specs.append({
            'center': center,
            'radius': PINION_COLLAR_RADIUS_MM,
            'angle': angle,
            'loop': list(reversed(collar_ccw)),
        })
        collar_loops.append((center, collar_ccw))
        post_loops.append((center, post_ccw))

    top_polygon = bridge_polygon_radial(outer, [dict(center_spec)] + collar_specs)
    top_triangles = triangulate_simple_polygon(top_polygon)

    triangles = []
    add_triangulated_horizontal_surface(triangles, bottom_triangles, 0.0, normal_up=False)
    add_triangulated_horizontal_surface(triangles, top_triangles, CARRIER_PLATE_THICKNESS_MM, normal_up=True)
    add_outer_wall(triangles, outer, 0.0, CARRIER_PLATE_THICKNESS_MM)
    add_inner_wall(triangles, center_loop_ccw, 0.0, CARRIER_PLATE_THICKNESS_MM)

    for (center, collar_loop), (_center_check, post_loop) in zip(collar_loops, post_loops):
        if center != _center_check:
            raise AssertionError('collar/post center mismatch')
        add_outer_wall(triangles, collar_loop, CARRIER_PLATE_THICKNESS_MM, PINION_BOTTOM_Z_MM)
        add_annular_strip(triangles, post_loop, collar_loop, PINION_BOTTOM_Z_MM, normal_up=True)
        add_outer_wall(triangles, post_loop, PINION_BOTTOM_Z_MM, PINION_POST_TOP_Z_MM)
        add_centered_disk_cap(triangles, center, PINION_POST_RADIUS_MM,
                              PINION_POST_TOP_Z_MM, normal_up=True, segments=hole_segments)

    return triangles, {
        'dimensions': dimensions,
        'plate_thickness_mm': CARRIER_PLATE_THICKNESS_MM,
        'center_bore_nominal_radius_mm': CARRIER_CENTER_BORE_RADIUS_MM,
        'post_centers_mm': [[center[0], center[1]] for center in post_centers],
        'post_radius_mm': PINION_POST_RADIUS_MM,
        'post_top_z_mm': PINION_POST_TOP_Z_MM,
        'collar_radius_mm': PINION_COLLAR_RADIUS_MM,
        'collar_top_z_mm': PINION_BOTTOM_Z_MM,
        'collar_contact': 'intentional planar bearing contact with pinion bottom at nominal assembly',
        'solid_note': 'single exact heightfield manifold; no embedded overlapping post or collar shells',
        'horizontal_triangulation': {
            'method': 'radial hole bridging plus deterministic ear clipping',
            'bottom_cap_triangles': len(bottom_triangles),
            'top_cap_triangles': len(top_triangles),
            'hole_segments': hole_segments,
        },
    }


def build_cradle_mesh(config):
    """Build the cradle as one exact stepped solid of revolution.

    The spindle is continuous with the base rather than a separate overlapping
    shell: bottom disk, outer base wall, exposed top annulus, spindle wall,
    and top disk share perimeter vertices at every transition.
    """
    segments = 192
    base_outer = circle_loop(CRADLE_BASE_RADIUS_MM, segments)
    spindle_outer = circle_loop(CRADLE_POST_RADIUS_MM, segments)
    triangles = []
    add_disk_cap(triangles, CRADLE_BASE_RADIUS_MM, 0.0, normal_up=False, segments=segments)
    add_outer_wall(triangles, base_outer, 0.0, CRADLE_BASE_THICKNESS_MM)
    add_annular_strip(triangles, spindle_outer, base_outer, CRADLE_BASE_THICKNESS_MM, normal_up=True)
    add_outer_wall(triangles, spindle_outer, CRADLE_BASE_THICKNESS_MM, CRADLE_POST_TOP_Z_MM)
    add_disk_cap(triangles, CRADLE_POST_RADIUS_MM, CRADLE_POST_TOP_Z_MM, normal_up=True, segments=segments)
    return triangles, {
        'base_radius_mm': CRADLE_BASE_RADIUS_MM,
        'base_diameter_mm': CRADLE_BASE_RADIUS_MM * 2.0,
        'base_thickness_mm': CRADLE_BASE_THICKNESS_MM,
        'post_radius_mm': CRADLE_POST_RADIUS_MM,
        'post_top_z_mm': CRADLE_POST_TOP_Z_MM,
        'solid_note': 'single stepped solid-of-revolution manifold; no embedded overlapping spindle shell',
    }


# ---------------------------------------------------------------------------
# Exact faceted-boundary collision and fit audit
# ---------------------------------------------------------------------------


def orient2d(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def on_segment(a, b, p):
    eps = 1.0e-10
    return (min(a[0], b[0]) - eps <= p[0] <= max(a[0], b[0]) + eps
            and min(a[1], b[1]) - eps <= p[1] <= max(a[1], b[1]) + eps)


def segments_intersect_open(a, b, c, d):
    eps = 1.0e-11
    o1 = orient2d(a, b, c)
    o2 = orient2d(a, b, d)
    o3 = orient2d(c, d, a)
    o4 = orient2d(c, d, b)
    if abs(o1) < eps and on_segment(a, b, c):
        return True
    if abs(o2) < eps and on_segment(a, b, d):
        return True
    if abs(o3) < eps and on_segment(c, d, a):
        return True
    if abs(o4) < eps and on_segment(c, d, b):
        return True
    return (o1 > 0.0) != (o2 > 0.0) and (o3 > 0.0) != (o4 > 0.0)


def point_in_polygon(point, polygon):
    x, y = point
    inside = False
    for index, a in enumerate(polygon):
        b = polygon[(index + 1) % len(polygon)]
        if (a[1] > y) != (b[1] > y):
            crossing_x = a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
            if x < crossing_x:
                inside = not inside
    return inside


def point_segment_distance(a, b, p):
    vx = b[0] - a[0]
    vy = b[1] - a[1]
    length2 = vx * vx + vy * vy
    if length2 <= EPS:
        return math.hypot(p[0] - a[0], p[1] - a[1])
    t = ((p[0] - a[0]) * vx + (p[1] - a[1]) * vy) / length2
    t = max(0.0, min(1.0, t))
    x = a[0] + t * vx
    y = a[1] + t * vy
    return math.hypot(p[0] - x, p[1] - y)


def segment_distance(a, b, c, d):
    if segments_intersect_open(a, b, c, d):
        return 0.0
    return min(
        point_segment_distance(a, b, c),
        point_segment_distance(a, b, d),
        point_segment_distance(c, d, a),
        point_segment_distance(c, d, b),
    )


def polygon_segments(loop):
    return [(loop[index], loop[(index + 1) % len(loop)]) for index in range(len(loop))]


def grid_index_segments(segments, cell_size):
    grid = {}
    for index, (a, b) in enumerate(segments):
        x0 = min(a[0], b[0])
        x1 = max(a[0], b[0])
        y0 = min(a[1], b[1])
        y1 = max(a[1], b[1])
        ix0 = int(math.floor(x0 / cell_size))
        ix1 = int(math.floor(x1 / cell_size))
        iy0 = int(math.floor(y0 / cell_size))
        iy1 = int(math.floor(y1 / cell_size))
        for ix in range(ix0, ix1 + 1):
            for iy in range(iy0, iy1 + 1):
                grid.setdefault((ix, iy), []).append(index)
    return grid


def boundary_clearance(loop_a, loop_b, search_radius=1.0):
    """Return (crosses, minimum distance) for two closed faceted polylines."""
    segments_a = polygon_segments(loop_a)
    segments_b = polygon_segments(loop_b)
    cell = search_radius
    grid = grid_index_segments(segments_a, cell)
    best = float('inf')
    for a, b in segments_b:
        x0 = min(a[0], b[0]) - search_radius
        x1 = max(a[0], b[0]) + search_radius
        y0 = min(a[1], b[1]) - search_radius
        y1 = max(a[1], b[1]) + search_radius
        ix0 = int(math.floor(x0 / cell))
        ix1 = int(math.floor(x1 / cell))
        iy0 = int(math.floor(y0 / cell))
        iy1 = int(math.floor(y1 / cell))
        candidates = set()
        for ix in range(ix0, ix1 + 1):
            for iy in range(iy0, iy1 + 1):
                candidates.update(grid.get((ix, iy), ()))
        for candidate in candidates:
            c, d = segments_a[candidate]
            distance = segment_distance(a, b, c, d)
            if distance == 0.0:
                return True, 0.0
            if distance < best:
                best = distance
    if best == float('inf'):
        return False, search_radius
    return False, best


def transform_loop(loop, center, rotation):
    c = math.cos(rotation)
    s = math.sin(rotation)
    cx, cy = center
    return [(x * c - y * s + cx, x * s + y * c + cy) for x, y in loop]


def loops_overlap_or_touch(loop_a, loop_b):
    crosses, _distance = boundary_clearance(loop_a, loop_b, search_radius=1.0)
    if crosses:
        return True
    return point_in_polygon(loop_a[0], loop_b) or point_in_polygon(loop_b[0], loop_a)


def planet_centers(config, carrier_angle):
    result = []
    for base_angle in config['planet_base_angles_rad']:
        angle = base_angle + carrier_angle
        result.append((config['orbit_radius_mm'] * math.cos(angle),
                       config['orbit_radius_mm'] * math.sin(angle)))
    return result


def locked_mode_rates(config):
    """Angular rates per radian of carrier rotation for right-wheel-locked mode."""
    ratio = float(config['sun_teeth']) / float(config['planet_teeth'])
    return {
        'carrier': 1.0,
        'left_sun': 2.0,
        'right_sun': 0.0,
        'lower_pinion': 1.0 - ratio,
        'upper_pinion': 1.0 + ratio,
    }


def minimum_inradius(loop):
    best = float('inf')
    for index, a in enumerate(loop):
        b = loop[(index + 1) % len(loop)]
        best = min(best, point_segment_distance(a, b, (0.0, 0.0)))
    return best


def tooth_collision_audit(config, poses=360, planet_scale=1.0):
    """Audit exact faceted tooth boundaries in right-wheel-locked operation.

    The pose variable is carrier rotation.  All rotations obey the ideal
    fixed-axis gear relations of the planar differential.  The duplicate pair
    is the first pair rotated by pi; even tooth counts make that rotation an
    exact tooth-tooth symmetry, so both pairs share one consistent sun phase.
    """
    sun, _sun_angles, _sun_dims = sun_outline(config)
    planet, _planet_angles, _planet_dims = planet_outline(config)
    if planet_scale != 1.0:
        planet = [(x * planet_scale, y * planet_scale) for x, y in planet]
    phases = mesh_reference_phases(config)
    rates = locked_mode_rates(config)
    zp = config['planet_teeth']

    min_distance = float('inf')
    max_distance = 0.0
    worst = None
    collisions = []
    pair_names = ('pair1', 'pair2')

    for pose in range(poses):
        theta = TAU * pose / poses
        centers = planet_centers(config, theta)
        sun_left = transform_loop(sun, (0.0, 0.0),
                                  phases['left_sun_phase_rad'] + rates['left_sun'] * theta)
        sun_right = transform_loop(sun, (0.0, 0.0),
                                   phases['right_sun_phase_rad'] + rates['right_sun'] * theta)

        for pair_index, pair_name in enumerate(pair_names):
            lower_index = pair_index * 2
            upper_index = lower_index + 1
            mirror = math.pi * pair_index
            lower_rotation = (phases['lower_main_phase_rad'] + mirror
                              + rates['lower_pinion'] * theta)
            upper_rotation = (phases['upper_main_phase_rad'] + mirror
                              + rates['upper_pinion'] * theta)
            lower_main = transform_loop(planet, centers[lower_index], lower_rotation)
            upper_main = transform_loop(planet, centers[upper_index], upper_rotation)
            lower_bridge = transform_loop(
                planet, centers[lower_index],
                lower_rotation + phases['lower_bridge_timing_offset_rad']
            )
            upper_bridge = transform_loop(
                planet, centers[upper_index],
                upper_rotation + phases['upper_bridge_timing_offset_rad']
            )

            checks = (
                ('left_sun_to_lower_pinion', sun_left, lower_main),
                ('right_sun_to_upper_pinion', sun_right, upper_main),
                ('lower_bridge_to_upper_bridge', lower_bridge, upper_bridge),
            )
            for label, loop_a, loop_b in checks:
                crosses, distance = boundary_clearance(loop_a, loop_b, search_radius=1.0)
                contained = point_in_polygon(loop_a[0], loop_b) or point_in_polygon(loop_b[0], loop_a)
                collision = crosses or contained
                if distance < min_distance:
                    min_distance = distance
                    worst = {'pose_index': pose, 'theta_deg': math.degrees(theta), 'pair': pair_name, 'mesh': label}
                max_distance = max(max_distance, distance)
                if collision:
                    collisions.append({
                        'pose_index': pose,
                        'theta_deg': math.degrees(theta),
                        'pair': pair_name,
                        'mesh': label,
                        'boundary_crossing': crosses,
                        'containment_detected': contained,
                    })

    return {
        'poses_checked': poses,
        'angle_step_deg': 360.0 / poses,
        'operating_mode': 'right_locked; omega_left=2*carrier and omega_right=0',
        'rates_per_carrier_rad': rates,
        'collision_count': len(collisions),
        'collisions': collisions[:12],
        'minimum_tooth_boundary_clearance_mm': min_distance,
        'maximum_pose_boundary_clearance_mm': max_distance,
        'worst_clearance': worst,
        'clearance_search_radius_mm': 1.0,
        'model': 'exact faceted sun, main-pinion, and bridge-pinion polylines in their overlapping z tiers',
    }


def fit_clearance_audit(config):
    _planet, planet_angles, _planet_dims = planet_outline(config)
    pinion_bore = compensated_loop_radius_at_angles(PINION_BORE_RADIUS_MM, planet_angles)
    pinion_bore_inradius = minimum_inradius(pinion_bore)

    _sun, sun_angles, _sun_dims = sun_outline(config)
    upper_shaft_bore = compensated_loop_radius_at_angles(UPPER_SHAFT_BORE_RADIUS_MM, sun_angles)
    lower_hub_bore = compensated_loop_radius_at_angles(LOWER_SUN_BORE_RADIUS_MM, sun_angles)
    upper_shaft_bore_inradius = minimum_inradius(upper_shaft_bore)
    lower_hub_bore_inradius = minimum_inradius(lower_hub_bore)

    # The carrier center bore is the same compensated 64-sided hole written
    # into the carrier mesh; do not substitute the much denser tooth-outline
    # angular samples here, or the audit would overstate the fabricated fit.
    carrier_bore = compensated_centered_circle_loop((0.0, 0.0), CARRIER_CENTER_BORE_RADIUS_MM, 64, ccw=True)
    carrier_bore_inradius = minimum_inradius(carrier_bore)

    pinion_post_radial = pinion_bore_inradius - PINION_POST_RADIUS_MM
    spindle_to_upper_shaft = upper_shaft_bore_inradius - CRADLE_POST_RADIUS_MM
    upper_shaft_to_lower_hub = lower_hub_bore_inradius - UPPER_SHAFT_OUTER_RADIUS_MM
    lower_hub_to_carrier = carrier_bore_inradius - LOWER_HUB_OUTER_RADIUS_MM
    coaxial_radial_minimum = min(spindle_to_upper_shaft, upper_shaft_to_lower_hub, lower_hub_to_carrier)
    wrong_tier = config['wrong_tier_radial_clearance_mm']
    neighbour_wrong_tier = config['wrong_tier_neighbour_clearance_mm']
    axial_lower_carrier = LOWER_SUN_BOTTOM_Z_MM - CARRIER_PLATE_THICKNESS_MM
    axial_lower_bridge = BRIDGE_BOTTOM_Z_MM - LOWER_SUN_TOP_Z_MM
    axial_bridge_upper = UPPER_SUN_BOTTOM_Z_MM - BRIDGE_TOP_Z_MM
    collar_contact_gap = PINION_BOTTOM_Z_MM - PINION_BOTTOM_Z_MM

    fits = {
        'pinion_post': {
            'bore_inradius_mm': pinion_bore_inradius,
            'post_radius_mm': PINION_POST_RADIUS_MM,
            'radial_clearance_mm': pinion_post_radial,
            'invariant_under_carrier_rotation': True,
        },
        'coaxial_shaft_stack': {
            'spindle_to_upper_shaft_bore_radial_mm': spindle_to_upper_shaft,
            'upper_shaft_outer_to_lower_hub_bore_radial_mm': upper_shaft_to_lower_hub,
            'lower_hub_outer_to_carrier_bore_radial_mm': lower_hub_to_carrier,
            'minimum_coaxial_radial_clearance_mm': coaxial_radial_minimum,
            'upper_shaft_bore_inradius_mm': upper_shaft_bore_inradius,
            'lower_hub_bore_inradius_mm': lower_hub_bore_inradius,
            'carrier_bore_inradius_mm': carrier_bore_inradius,
            'invariant_under_carrier_rotation': True,
        },
        'wrong_tier_sun_to_neck_radial_mm': wrong_tier,
        'active_pinion_to_neighbour_neck_radial_mm': neighbour_wrong_tier,
        'axial_separations': {
            'carrier_top_to_lower_sun_bottom_mm': axial_lower_carrier,
            'lower_sun_top_to_bridge_bottom_mm': axial_lower_bridge,
            'bridge_top_to_upper_sun_bottom_mm': axial_bridge_upper,
        },
        'intentional_bearing_contacts': {
            'carrier_collar_to_pinion_bottom_gap_mm': collar_contact_gap,
            'cradle_base_to_carrier_bottom_gap_mm': 0.0,
            'cradle_base_to_lower_hub_end_gap_mm': 0.0,
            'cradle_base_to_upper_shaft_end_gap_mm': 0.0,
        },
    }
    minimum = min(
        pinion_post_radial,
        coaxial_radial_minimum,
        wrong_tier,
        neighbour_wrong_tier,
        axial_lower_carrier,
        axial_lower_bridge,
        axial_bridge_upper,
    )
    fits['minimum_fit_or_separation_clearance_mm'] = minimum
    return fits


def full_audit(config, poses=360):
    tooth = tooth_collision_audit(config, poses=poses)
    fits = fit_clearance_audit(config)
    minimum_tooth = tooth['minimum_tooth_boundary_clearance_mm']
    minimum_fit = fits['minimum_fit_or_separation_clearance_mm']
    collision_count = tooth['collision_count']
    return {
        'tooth_interference': tooth,
        'fits': fits,
        'rigid_body_collision_count': collision_count,
        'minimum_tooth_clearance_mm': minimum_tooth,
        'minimum_axle_radial_clearance_mm': min(
            fits['pinion_post']['radial_clearance_mm'],
            fits['coaxial_shaft_stack']['minimum_coaxial_radial_clearance_mm'],
        ),
        'minimum_fdm_clearance_mm': min(minimum_tooth, minimum_fit),
        'minimum_required_fdm_clearance_mm': MIN_FDM_CLEARANCE_MM,
        'minimum_structural_wall_mm': MIN_STRUCTURAL_WALL_MM,
        'structural_walls': {
            'pinion_neck_wall_mm': config['pinion_neck_radius_mm'] - PINION_BORE_RADIUS_MM,
            'upper_shaft_tube_wall_mm': UPPER_SHAFT_OUTER_RADIUS_MM - UPPER_SHAFT_BORE_RADIUS_MM,
            'lower_hub_tube_wall_mm': LOWER_HUB_OUTER_RADIUS_MM - LOWER_SUN_BORE_RADIUS_MM,
            'sun_root_to_bore_wall_mm': config['sun_root_radius_mm'] - LOWER_SUN_BORE_RADIUS_MM,
            'carrier_stock_beyond_collar_mm': config['carrier_collar_radial_margin_mm'],
        },
        'rigid_body_pose_audit': {
            'poses_checked': poses,
            'collision_count': collision_count,
            'minimum_clearance_by_pair_mm': {
                'meshing_tooth_boundaries_mm': minimum_tooth,
                'pinion_post_to_pinion_bore_radial_mm': fits['pinion_post']['radial_clearance_mm'],
                'spindle_to_upper_shaft_bore_radial_mm': fits['coaxial_shaft_stack']['spindle_to_upper_shaft_bore_radial_mm'],
                'upper_shaft_outer_to_lower_hub_bore_radial_mm': fits['coaxial_shaft_stack']['upper_shaft_outer_to_lower_hub_bore_radial_mm'],
                'lower_hub_outer_to_carrier_bore_radial_mm': fits['coaxial_shaft_stack']['lower_hub_outer_to_carrier_bore_radial_mm'],
                'wrong_tier_sun_to_pinion_neck_radial_mm': fits['wrong_tier_sun_to_neck_radial_mm'],
                'active_pinion_to_neighbour_neck_radial_mm': fits['active_pinion_to_neighbour_neck_radial_mm'],
                'carrier_top_to_lower_sun_bottom_axial_mm': fits['axial_separations']['carrier_top_to_lower_sun_bottom_mm'],
                'lower_sun_top_to_bridge_bottom_axial_mm': fits['axial_separations']['lower_sun_top_to_bridge_bottom_mm'],
                'bridge_top_to_upper_sun_bottom_axial_mm': fits['axial_separations']['bridge_top_to_upper_sun_bottom_mm'],
            },
            'minimum_clearance_across_all_checked_pairs_mm': min(minimum_tooth, minimum_fit),
        },
    }


# ---------------------------------------------------------------------------
# Binary STL output and manifest generation
# ---------------------------------------------------------------------------


def write_binary_stl(path, triangles, header_text):
    header = header_text.encode('ascii', 'replace')[:80].ljust(80, b' ')
    with path.open('wb') as handle:
        handle.write(header)
        handle.write(struct.pack('<I', len(triangles)))
        for a, b, c in triangles:
            normal = normal_for(a, b, c)
            handle.write(struct.pack('<3f', *normal))
            handle.write(struct.pack('<3f', *a))
            handle.write(struct.pack('<3f', *b))
            handle.write(struct.pack('<3f', *c))
            handle.write(struct.pack('<H', 0))


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(65536), b''):
            digest.update(chunk)
    return digest.hexdigest()


def rounded(value, digits=9):
    if isinstance(value, float):
        return round(value, digits)
    return value


def clean_json(value):
    if isinstance(value, dict):
        return {str(key): clean_json(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean_json(item) for item in value]
    if isinstance(value, float):
        return round(value, 10)
    return value


def part_file_name(key, config):
    return PART_FILE_NAMES[key].format(
        sun_teeth=config['sun_teeth'],
        planet_teeth=config['planet_teeth'],
        carrier_teeth=config['carrier_teeth'],
    )


def build_all_parts(config):
    left_sun_mesh, left_sun_meta = build_sun_mesh(config, 'left')
    right_sun_mesh, right_sun_meta = build_sun_mesh(config, 'right')
    lower_mesh, lower_meta = build_pinion_mesh('lower', config)
    upper_mesh, upper_meta = build_pinion_mesh('upper', config)
    carrier_mesh, carrier_meta = build_carrier_mesh(config)
    cradle_mesh, cradle_meta = build_cradle_mesh(config)

    # The mirrored pair uses the same two stepped pinion solids.  Separate file
    # entries make the two-pair bill of materials explicit rather than relying
    # on a hidden quantity annotation.
    return {
        'left_sun': (left_sun_mesh, dict(left_sun_meta, assembly_z_bottom_mm=0.0)),
        'right_sun': (right_sun_mesh, dict(right_sun_meta, assembly_z_bottom_mm=0.0)),
        'planet_pair1_lower': (lower_mesh, dict(lower_meta, pair=1, assembly_z_bottom_mm=PINION_BOTTOM_Z_MM)),
        'planet_pair1_upper': (upper_mesh, dict(upper_meta, pair=1, assembly_z_bottom_mm=PINION_BOTTOM_Z_MM)),
        'planet_pair2_lower': (lower_mesh, dict(lower_meta, pair=2, mirrored_copy_of='planet_pair1_lower', assembly_z_bottom_mm=PINION_BOTTOM_Z_MM)),
        'planet_pair2_upper': (upper_mesh, dict(upper_meta, pair=2, mirrored_copy_of='planet_pair1_upper', assembly_z_bottom_mm=PINION_BOTTOM_Z_MM)),
        'carrier': (carrier_mesh, carrier_meta),
        'cradle': (cradle_mesh, cradle_meta),
    }


def generate(output_dir=ROOT, config=None, poses=360):
    if config is None:
        config = make_config()
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    stl_dir = output_dir / 'stl'
    stl_dir.mkdir(parents=True, exist_ok=True)

    parts = build_all_parts(config)
    audit = full_audit(config, poses=poses)
    if audit['rigid_body_collision_count'] != 0:
        raise AssertionError('generated design has rigid-body collisions: ' + repr(audit['tooth_interference']['collisions'][:2]))
    if audit['minimum_fdm_clearance_mm'] < MIN_FDM_CLEARANCE_MM:
        raise AssertionError('generated design violates the minimum FDM clearance: %.9f' % audit['minimum_fdm_clearance_mm'])
    for wall_name, wall in audit['structural_walls'].items():
        if wall < MIN_STRUCTURAL_WALL_MM:
            raise AssertionError('%s violates minimum structural wall: %.9f' % (wall_name, wall))

    manifest = {
        'schema': 'spurdifflab.dimensions.v1',
        'units': 'mm',
        'coordinate_note': 'STL files are print-oriented with z=0 at the bed; both suns are gear-side-down and support-free, stepped pinions use support-free tapered transitions, and assembly z values are carrier-local metadata',
        'configuration': config,
        'kinematics': {
            'identity': 'omega_carrier = 0.5 * (omega_left + omega_right)',
            'fixed_carrier_ratio_left_to_right': -1.0,
            'planet_chain': 'left sun -> lower pinion -> meshing upper pinion -> right sun',
            'modes': {mode: speed_state(mode, 1.0) for mode in ('straight', 'right_locked', 'counter_rotating')},
        },
        'assembly_z_mm': {
            'carrier_plate_bottom': 0.0,
            'carrier_plate_top': CARRIER_PLATE_THICKNESS_MM,
            'lower_sun_bottom': LOWER_SUN_BOTTOM_Z_MM,
            'lower_sun_top': LOWER_SUN_TOP_Z_MM,
            'bridge_bottom': BRIDGE_BOTTOM_Z_MM,
            'bridge_top': BRIDGE_TOP_Z_MM,
            'upper_sun_bottom': UPPER_SUN_BOTTOM_Z_MM,
            'upper_sun_top': UPPER_SUN_TOP_Z_MM,
            'pinion_bottom': PINION_BOTTOM_Z_MM,
            'pinion_top': PINION_TOP_Z_MM,
        },
        'mesh_timing': mesh_reference_phases(config),
        'audit': audit,
        'parts': {},
    }

    for key, (triangles, metadata) in parts.items():
        metrics = validate_closed_positive_mesh(key, triangles)
        orientation = print_orientation_report(triangles)
        if orientation['bed_contact_area_mm2'] <= 0.0:
            raise AssertionError('%s has no bed-contact surface in print orientation' % key)
        if orientation['overhang_beyond_45_deg_mm2'] != 0.0:
            raise AssertionError('%s has %.12g mm^2 of overhang beyond 45 deg' % (
                key, orientation['overhang_beyond_45_deg_mm2']))
        if orientation['overlapping_flat_area_mm2'] != 0.0:
            raise AssertionError('%s has %.12g mm^2 of flat surface folded back on itself' % (
                key, orientation['overlapping_flat_area_mm2']))
        file_name = part_file_name(key, config)
        path = stl_dir / file_name
        write_binary_stl(path, triangles, 'SpurDiffLab ' + key)
        manifest['parts'][key] = clean_json({
            'file': 'stl/' + file_name,
            'bytes': path.stat().st_size,
            'sha256': sha256_file(path),
            'triangles': len(triangles),
            'signed_volume_mm3': metrics['volume_mm3'],
            'edge_count': metrics['edge_count'],
            'bounds': metrics['bounds'],
            'print_orientation': orientation,
            'metadata': metadata,
        })

    dimensions_path = output_dir / 'dimensions.json'
    dimensions_path.write_text(json.dumps(clean_json(manifest), indent=2, sort_keys=True) + '\n', encoding='utf-8')
    return manifest


def parse_args():
    parser = argparse.ArgumentParser(description='Generate SpurDiffLab printable planar spur-differential STL files.')
    parser.add_argument('--module', type=float, default=DEFAULT_MODULE_MM, help='gear module in mm (default %(default)s)')
    parser.add_argument('--backlash', type=float, default=DEFAULT_BACKLASH_TOTAL_MM,
                        help='total printed tooth backlash in mm (default %(default)s)')
    parser.add_argument('--sun-teeth', type=int, default=DEFAULT_SUN_TEETH, help='output sun tooth count')
    parser.add_argument('--planet-teeth', type=int, default=DEFAULT_PLANET_TEETH, help='planet pinion tooth count')
    parser.add_argument('--carrier-teeth', type=int, default=DEFAULT_CARRIER_TEETH, help='carrier ring-drive tooth count')
    parser.add_argument('--poses', type=int, default=360, help='collision-audit poses across one carrier revolution')
    parser.add_argument('--output', type=str, default=str(ROOT), help='output directory for STL files and dimensions.json')
    return parser.parse_args()


def main():
    args = parse_args()
    if args.poses < 8:
        raise SystemExit('--poses must be at least 8')
    config = make_config(args.module, args.backlash, args.sun_teeth, args.planet_teeth, args.carrier_teeth)
    manifest = generate(Path(args.output), config=config, poses=args.poses)
    total_triangles = sum(part['triangles'] for part in manifest['parts'].values())
    print('SpurDiffLab generation complete')
    print('parts: %d, triangles: %d' % (len(manifest['parts']), total_triangles))
    print('collision audit: %d poses, %d collisions, minimum clearance %.4f mm' % (
        manifest['audit']['rigid_body_pose_audit']['poses_checked'],
        manifest['audit']['rigid_body_collision_count'],
        manifest['audit']['minimum_fdm_clearance_mm'],
    ))
    print('dimensions: ' + str(Path(args.output) / 'dimensions.json'))


if __name__ == '__main__':
    main()
