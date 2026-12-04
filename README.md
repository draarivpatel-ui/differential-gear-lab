# SpurDiffLab — Printable Planar Spur-Gear Differential CAD & Speed-Averaging Kit

SpurDiffLab is a zero-dependency, local-only educational CAD and interactive-math kit for the Instructables **Made with Math** contest. It models a planar spur-gear differential whose carrier speed is the exact arithmetic average of two coaxial output sun gears:

```text
omega_carrier = 0.5 * (omega_left + omega_right)
```

> **Fabrication status:** this repository is intentionally **CAD-render-only**. No physical print has been made for this entry, no printer test is claimed, and all mechanism images/assets are mathematical schematics or CAD-derived geometry. Do not claim physical fabrication from this repository alone.

## What is included

- `cad/generate_differential.py` — parametric pure-Python binary STL generator.
- `cad/spurdiff_reference.scad` — readable OpenSCAD parametric reference model.
- `cad/stl/` — generated watertight binary STL kit.
- `cad/dimensions.json` — dimensions, hashes, mesh metrics, assembly z tiers, timing phases, and audit results.
- `src/differential_kinematics.py` — exact rational-arithmetic kinematics module.
- `index.html` — self-contained offline HTML5/Canvas interactive studio.
- `tests/test_suite.py` — deterministic standard-library verification suite.

Everything uses the Python or JavaScript standard environment only. There are **zero external dependencies**, no CDN assets, no package installation step, and no network service.

## Quick start

From this directory:

```bash
python3 cad/generate_differential.py
python3 -m unittest
```

Open `index.html` directly in a browser. It does not need a server.

Optional parametric regeneration example:

```bash
python3 cad/generate_differential.py --module 2.0 --backlash 0.75 --sun-teeth 20 --planet-teeth 16 --carrier-teeth 48
```

The generator enforces the design limits during generation. Unsafe parameter combinations fail rather than writing questionable STL files.

## Printable STL kit

The default kit is explicit about quantity: the two sun files are distinct because their integral coaxial shaft/hub geometry differs, and each pinion file name identifies one member of one of the two balanced meshing pairs.

| STL | Count in mechanism | Role |
|---|---:|---|
| `stl/left_output_sun_20t.stl` | 1 | left output sun, lower z tier, integral hollow printed hub |
| `stl/right_output_sun_20t.stl` | 1 | right output sun, upper z tier, integral nested hollow printed shaft |
| `stl/planet_pinion_pair1_lower_16t.stl` | 1 | pair 1 lower-sun-meshing stepped pinion |
| `stl/planet_pinion_pair1_upper_16t.stl` | 1 | pair 1 upper-sun-meshing stepped pinion |
| `stl/planet_pinion_pair2_lower_16t.stl` | 1 | pair 2 lower-sun-meshing stepped pinion |
| `stl/planet_pinion_pair2_upper_16t.stl` | 1 | pair 2 upper-sun-meshing stepped pinion |
| `stl/carrier_frame_ring_drive_48t.stl` | 1 | rotating carrier frame with external ring-drive teeth |
| `stl/tabletop_display_cradle.stl` | 1 | tabletop base and coaxial display spindle |

Default maximum footprints are below the 180 × 180 mm bed limit. The largest moving part is the 100 mm diameter carrier; the display cradle is 150 mm diameter.

## Print orientation and support expectations

No physical print has been made, so this section is geometric preparation rather than slicer verification.

- Both output sun STLs are exported gear-side-down. The broad gear annulus is the bed-contact surface and the hollow shaft or hub rises above it. In this shipped orientation neither sun has a downward-facing horizontal surface above z = 0, so the sun bodies are designed to print without support. The STL orientation is a print orientation, not the assembled pose; `dimensions.json` keeps the active gear z tiers as carrier-local assembly metadata.
- The stepped planet pinions remain upright in their assembly-axis orientation. Their raised gear sections still have horizontal underside shoulders. For a first physical print, enable supports for those shoulders or deliberately validate a bridging-oriented slicer setup. That is untested starting guidance, not a measured print result.

Tilt is measured here from a vertical wall (`0 deg`) towards a flat ceiling
(`90 deg`), so an area beyond `45 deg` is an overhang that a slicer would
normally support. The generator measures each file as it is stored and records
the result under `print_orientation` in `cad/dimensions.json`:

| File | Bed contact (mm2) | Downward area beyond 45 deg (mm2) |
| --- | ---: | ---: |
| `tabletop_display_cradle.stl` | 17668.3 | 0 |
| `carrier_frame_ring_drive_48t.stl` | 6864.9 | 0 |
| `right_output_sun_20t.stl` | 1163.2 | 0 |
| `left_output_sun_20t.stl` | 1084.6 | 0 |
| `planet_pinion_pair1_lower_16t.stl` and `planet_pinion_pair2_lower_16t.stl` | 711.9 | 217.4 |
| `planet_pinion_pair1_upper_16t.stl` and `planet_pinion_pair2_upper_16t.stl` | 494.5 | 434.9 |

Every file except the pinions is free of overhang beyond `45 deg` as shipped.
Each lower pinion has `217.4 mm2` and each upper pinion `434.9 mm2` of flat
underside beneath a raised gear section: one shoulder under the bridge gear on
every pinion, plus one under the active gear on the upper pinion, whose active
gear sits at the top. These are the true face areas. The generator
triangulates each shoulder so that no triangle folds back over its neighbour,
and the suite checks that on the stored coordinates. Turning a pinion cannot
remove the overhang, because its bridge gear is flanked by narrower neck
sections, so one face of the bridge gear is always an unsupported shoulder.

Each file is one closed shell. The generator and the test suite pair edges on
the `float32` coordinates stored in the binary file, with no rounding or vertex
welding, and count `0` boundary edges, `0` non-manifold edges, and `0`
inconsistently oriented edges. They also check that no horizontal level has
flat faces pointing both up and down, which is how a folded triangle would
show, and that every file rests on more than `50 mm2` of bed contact.

## Mechanism architecture

A conventional open differential is often built with bevel gears. This kit uses a planar spur-gear analogue:

1. Two 20-tooth output sun gears are coaxial but sit in separate z tiers.
2. Each stepped 16-tooth planet pinion has one wide active gear section aligned with its assigned sun tier.
3. A narrowed neck passes beside the opposite-tier sun with radial clearance.
4. The lower and upper pinion in each pair meet through wide bridge-gear sections in a middle tier.
5. Two identical pairs are placed 180° apart for balance.
6. The carrier frame is itself an external-tooth ring-drive gear and carries four integral pinion posts.
7. The left sun's hollow printed hub passes through the carrier bore; the right sun's narrower hollow printed shaft passes inside that hub; the fixed cradle spindle passes inside the right shaft. The nested printed coaxial stack preserves independent rotation without separate shafts, bearings, spacers, or fasteners.
8. The circular tabletop cradle provides the fixed center spindle and a stable display base.

The bridge teeth are rotationally timed into the stepped pinion solids. The offsets are small, explicit, and recorded in `dimensions.json`; there are no separate timing fasteners or hardware.

## Exact mathematics

In the carrier reference frame, the gear chain consists of three external meshes:

- left sun ↔ lower pinion,
- lower pinion ↔ upper pinion,
- upper pinion ↔ right sun.

Each external mesh contributes one sign reversal. Three reversals make the output suns counter-rotate when the carrier is fixed. Writing the fixed-axis mesh constraints in the carrier frame gives:

```text
z_s(omega_left - omega_carrier) + z_p(omega_lower - omega_carrier) = 0
z_p(omega_lower - omega_carrier) + z_p(omega_upper - omega_carrier) = 0
z_p(omega_upper - omega_carrier) + z_s(omega_right - omega_carrier) = 0
```

Eliminating the pinion speeds yields:

```text
omega_left + omega_right = 2 * omega_carrier
omega_carrier = 0.5 * (omega_left + omega_right)
```

The canonical demonstrations are:

| Mode | left | right | carrier |
|---|---:|---:|---:|
| straight driving | +1 | +1 | +1 |
| one wheel locked | +2 | 0 | +1 |
| counter-rotating | +1 | −1 | 0 |

`src/differential_kinematics.py` evaluates these relationships with `fractions.Fraction`, so the reference residuals are exact zero rather than fitted decimals.

## CAD design rules and audit

Default design constraints:

- minimum intended FDM clearance: **0.35 mm**;
- minimum structural wall/stock: **2.4 mm**;
- maximum print footprint: **180 × 180 mm**;
- backlash-thinned involute-inspired spur teeth;
- exact faceted boundaries used for both STL creation and collision checking.

The default generated audit currently reports:

- 360 carrier poses checked at 1° intervals in right-output-locked operation;
- zero rigid-body collisions;
- minimum meshing-tooth boundary clearance of approximately 0.356 mm;
- minimum axle/spindle radial clearance of 0.360 mm in the compensated faceted bores;
- all structural wall checks above 2.4 mm.

The audit is deliberately conservative in the sense that the faceted polylines written into the STL are the same polylines checked for interference. Intentional planar bearing contact is labeled separately in `dimensions.json` rather than silently treated as clearance.

## Offline interactive studio

`index.html` is a single self-contained HTML file. It includes:

- Canvas animation of all three operating modes;
- live angular-velocity bars and an eight-second rolling plot;
- ideal 50/50 open-differential torque split plot;
- a deterministic 30 second judge demo with cancel and replay controls;
- standalone SVG export of the current schematic;
- no external scripts, fonts, images, network calls, analytics, or storage requirements.

The canvas is a teaching schematic: it offsets the coaxial z tiers slightly on screen so both suns are visible. The binary STL files and `dimensions.json` are the authoritative geometry.

## Verification

Run:

```bash
python3 -m unittest
```

The deterministic suite verifies:

- exact averaging residuals below 1e-12 (indeed exact zero in the canonical float witnesses);
- rational residuals for all three canonical modes;
- 360-pose zero-collision and clearance audit;
- positive-control collision sensitivity;
- binary STL length, triangle count, unit normals, non-degenerate area, manifold edge pairing, positive signed volume, z-bed placement, 180 mm bed fit, and no folded flat faces;
- manifest hashes and file metrics;
- self-contained offline HTML requirements;
- dependency-free OpenSCAD reference structure;
- documentation honesty, absence of local machine paths, and absence of fabricated physical-print claims.

## Regeneration and determinism

The generator writes binary STLs and a manifest containing SHA-256 hashes. It uses no randomness, network access, wall-clock timestamps, machine-specific absolute paths, or environment-dependent data. Re-running the same parameters produces the same geometry and audit.

## License

MIT. See `LICENSE`.
