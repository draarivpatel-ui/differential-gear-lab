# Instructables Worksheet — SpurDiffLab

## Entry identification

- **Working title:** SpurDiffLab — Printable Planar Spur-Gear Differential CAD & Speed-Averaging Kit
- **Contest:** Instructables “Made with Math”
- **Contest deadline noted for planning:** January 25, 2027
- **Entry status:** planning worksheet and local CAD/software package only
- **Fabrication disclosure:** **CAD-render-only**; **no physical print has been made** for this entry. No printer test, print photograph, measured print time, material consumption, or physical assembly result is claimed.

## Elevator summary

SpurDiffLab turns the differential equation

```text
omega_carrier = 0.5 * (omega_left + omega_right)
```

into a planar, printable-looking tabletop mechanism made entirely from spur gears. Two coaxial output sun gears sit in separate z tiers. Two balanced pairs of stepped planet pinions connect those tiers through a central pinion-pinion mesh. A ring-toothed carrier frame drives the assembly, while an offline interactive canvas lets a judge run the three decisive speed cases without installing anything.

## Why it fits “Made with Math”

The project is mathematical at every level:

1. **Exact kinematics:** the open-differential average is derived from three fixed-axis external-gear constraints in the carrier frame.
2. **Parametric gear geometry:** involute-inspired tooth flanks are generated from module, tooth count, pressure angle, and backlash rather than drawn as decorative teeth.
3. **Computational geometry:** the STL generator emits directed triangle meshes and audits the same faceted boundaries for interference.
4. **Numerical verification:** exact rational arithmetic proves zero residual for the kinematic identity; deterministic tests check 360 mechanism poses.
5. **Interactive visualization:** the canvas studio animates angular velocities and the ideal 50/50 torque split in real time.

## Mechanism explanation for the final article

A bevel-gear differential is compact but difficult to print as a flat teaching model. SpurDiffLab uses the less familiar planar spur-chain arrangement:

```text
left output sun
    ↓ external mesh
lower stepped pinion
    ↓ external pinion-pinion bridge mesh
upper stepped pinion
    ↓ external mesh
right output sun
```

Each external mesh reverses direction once. Three reversals mean that, with the carrier fixed, the two outputs rotate oppositely. When the carrier is free to rotate, the same constraints produce the arithmetic mean:

```text
omega_left + omega_right = 2 * omega_carrier
```

The two duplicate pinion pairs are 180° apart for visual balance. They are not redundant in the CAD audit: both pairs are included in the 360-pose faceted-boundary check.

## CAD package contents

| Asset | Purpose | Honesty note |
|---|---|---|
| `cad/generate_differential.py` | parametric binary STL generator | authoritative fabrication geometry |
| `cad/spurdiff_reference.scad` | human-readable OpenSCAD reference | simplified trapezoidal teeth; not the audit source |
| `cad/stl/` | eight STL files | generated locally, not yet physically fabricated |
| `cad/dimensions.json` | manifest, hashes, z tiers, metrics, timing phases, clearances | machine-checkable evidence |
| `index.html` | offline interactive judge demo | schematic visualization, not a photographic claim |
| `tests/test_suite.py` | deterministic verification suite | run locally with standard Python |

## Planned Instructables steps

1. **Introduce the averaging rule.** Show the three canonical speed triples in a table.
2. **Explain the planar gear chain.** Use a top-view schematic with color-coded z tiers.
3. **Derive the equation.** Eliminate pinion speeds from the three carrier-frame gear constraints.
4. **Show the parametric CAD.** Explain module, backlash, stepped pinions, bridge timing, and the carrier ring teeth.
5. **Show the verification.** Include the 360-pose collision table and exact zero-residual tests.
6. **Show the offline studio.** Include screen captures or exported SVG schematics.
7. **Discuss fabrication honestly.** Label all CAD as unprinted design work unless and until an actual print is independently made and documented.

## Current evidence that can be cited honestly

- Binary STLs are generated locally and validated as watertight manifold-edge meshes with positive signed volume.
- Every generated part fits within a 180 × 180 mm print-bed footprint.
- The generator enforces at least 0.35 mm audited one-sided FDM clearance and at least 2.4 mm structural stock in its checked features.
- The 360-pose audit reports zero rigid-body collisions for the default faceted design.
- Exact rational tests report zero residual for `omega_carrier - 0.5 * (omega_left + omega_right)` in all canonical modes.
- The interactive HTML file has no external dependencies and can operate from a local file.

These are computational results, not physical manufacturing results.

## What must not be claimed without new evidence

- That any part has been printed.
- That the mechanism has been assembled physically.
- That it survives load, torque, wear, or repeated use.
- Any print time, filament mass, resin volume, slicer profile, or printer model.
- Any dimensional measurement taken from a physical object.
- Any photograph presented as a real fabricated object.

## Offline judge demo plan

The demo button in `index.html` runs a fixed 30 second sequence:

| Time | Segment | Mathematical point |
|---:|---|---|
| 0–3 s | orientation | identify carrier, output tiers, and pinion pairs |
| 3–11 s | straight driving | left = right = carrier |
| 11–19 s | right output locked | left = 2 × carrier |
| 19–27 s | counter-rotating outputs | carrier = 0 |
| 27–30 s | summary | averaging identity remains exact |

Cancel and replay controls are present. The demo is deterministic in sequencing; only frame timing varies with browser refresh rate.

## Safety and scope notes

- This is a low-speed educational mechanism concept, not a vehicle driveline component.
- If a reader independently fabricates it, that reader should use appropriate material, inspect clearances, keep fingers away from moving teeth, and treat the model as a demonstration rather than a load-bearing machine part.
- The CAD package uses no separate fasteners, shafts, bearings, adhesives, spacers, or metal hardware in its design intent; its coaxial shafts and hubs are integral printed features of the gears and cradle.

## Asset checklist for a future submission

- [ ] CAD-rendered exploded view, clearly labeled as a render.
- [ ] SVG or screen capture of the offline studio, clearly labeled as a schematic.
- [ ] Table of STL metrics from `dimensions.json`.
- [ ] Short derivation diagram for the three external meshes.
- [ ] Test output summary reproduced exactly and dated from the actual run.
- [ ] Optional physical print section only if a real print is later made and separately documented; otherwise omit it entirely.

## Privacy and publication hygiene

The worksheet and project documentation intentionally contain no personal names, email addresses, usernames, machine-specific paths, or other personal information. All commands use repository-relative paths.
