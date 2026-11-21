# Wall bracket runs: the data behind the calculations

These are the runs of `eso3d`, the 3D "start with a solid and take out what is not needed" tool, on one
job: a 3D-printed (PETG) wall bracket that carries **50 N down and 15 N sideways** on a small pad at its tip,
150 mm out from the wall. The start is a solid frustum (80 x 100 mm at the wall, 20 x 20 mm at the tip); the
tool removes the material that carries the least stress, round by round, and checks the result with the 3D solver.
Every picture below is the solver's own output, drawn by the tool's own renderer.

> **A design aid, not a certified analysis.** The numbers come from a voxel finite-element model with
> library material values (PETG, 47 MPa allowable) and can be wrong. Nobody should rely on them for a
> real mounting without a qualified check. This project is third party and not affiliated with SolidCraft
> (see the main [README](../../README.md)).

## How to read the pictures

- Colour is **von Mises stress**: blue = 0, green, yellow, red = the **peak of that picture**. The bar under
  each picture runs from 0 to that peak, so **colours are not comparable between pictures**: use the numbers
  in the table (a red picture with a low peak is a calmer part than a green picture with a high one).
- The peak is taken *away from the load pad and the supports*, where a point load would give a meaningless spike.
- Runs 6 to 10 have two load cases (**down** 50 N and **side** 15 N) in three views (isometric, from the side,
  from above). **From run 11 on the loads are the "real" ones**: down and side together, the side load both
  ways, every force times 1.5 as a margin for knocks, so the two cases are **75 N down with 22.5 N sideways
  to +Y** and **to −Y**. Those runs are heavier for that reason alone. The checks use 1.25 mm voxels.
- "SF" is the safety factor against 47 MPa. From run 3 on the target was SF 4: a run stops, or a bar grows, when it would drop below.

## The runs

| Run | What changed | Mass | SF down / side | Tip moves down / side |
|---|---|---|---|---|
| 1 | first design: voxel staircase from the pyramid | 78.5 g (61.8 cm³) | 17.4 / 14.4 (2.5 mm grid) | 0.58 / 1.30 mm |
| 2 | run 1 smoothed: **failed** the finer check, thin diagonals vanished in the blur | | fails: 0.3 (side) | 843 mm down (load path broken) |
| 3 | minimum member 5 mm; smoothing that keeps the plate and pad exact | 92.5 g (72.9 cm³) | 5.5 / 8.0 | 1.3 / 3.8 mm |
| 4 | run 3 + two 4.5 mm countersunk screw holes | ~92 g (72.6 cm³) | 5.5 / 8.0 | 1.3 / 3.8 mm |
| 5 | run 3 + holes for 5 mm screws in 6 mm wall plugs (5.5 / 10.4 mm) | ~92 g (72.5 cm³) | 5.5 / 8.0 | 1.3 / 3.8 mm |
| [6](#run-6) | **round bars**: the 13 pillars of run 5 rebuilt as round bars with filleted joints | 93.7 g (73.8 cm³) | 7.6 / 15.0 | 0.92 / 0.67 mm |
| [7](#run-7) | two-way bar sizing: thinner where the stress is low, thicker where it is high | 74.3 g (58.5 cm³) | 4.3 / 6.8 | 2.4 / 1.6 mm |
| [8](#run-8) | run 7 + a slim frame instead of the full wall plate, **held only at the screws** | 57.9 g (45.6 cm³) | 4.1 / 6.8 | 6.0 / 3.3 mm |
| [9](#run-9) | run 8 + tapered bars | 57.3 g (45.1 cm³) | 4.1 / 5.7 | 7.8 / 3.5 mm |
| [10](#run-10) | run 8 + **the wall pushing back** where the plate presses on it (`hold=contact`) | 38.1 g (30.0 cm³) | 4.1 / 5.0 | 4.1 / 2.3 mm |
| [11](#run-11) | run 10 with the **real loads** (75 N down + 22.5 N side, both ways) | 74.1 g (58.3 cm³) | 5.1 / 4.3 | 1.7 / 3.6 mm |
| [12](#run-12) | run 11 + **weaker print layers** (plate on the bed): **failed**, one bar ran away (a bug) | 133.7 g (105.3 cm³) | none passed | |
| [12b](#run-12b) | run 12 with the bug fixed | 81.7 g (64.3 cm³) | 4.2 / 4.2 | 1.4 / 4.9 mm |
| [11b](#run-11b) | run 11 with the bug fixed + **buckling** of the pushed bars | 80.4 g (63.3 cm³) | 4.9 / 4.3 | 1.2 / 4.0 mm |

From run 11 on, the two numbers in the SF and tip columns are the two combined cases (side load to +Y / to −Y).

Things to know when comparing:

- Runs 6 and 7 are held on the **whole wall face**; runs 8 and 9 only **at the two screws** with no wall
  pushing back, which is the safe side but makes the tip move more. Like for like, run 6 held at the screws
  only gives SF 4.7 / 9.3 and a tip movement of 4.3 / 2.4 mm at 94 g, against run 8's 58 g at SF 4.1 / 6.8.
- Tapering (run 9) gained only about 1 % over run 8, because 11 of its 13 bars already sit at the 5 mm
  minimum, so there is nothing to taper.
- **Run 10 is the lightest under the original loads**: a third lighter than run 8 (38.1 against 57.9 g) with a tip that
  moves less, because the wall now carries the part of the load where the plate presses on it, so the frame
  strips shrink from 21.6 to 9.2 mm. The wall is modelled rigid and without friction. Not printed or tested yet.
- **Runs 11 and up carry 1.5 times the loads of runs 1 to 10**, together and the side load both ways, so
  they are not lighter or heavier than run 10 like for like.
- **Run 12 failed because of a bug**, not the design: a bar's own peak still counted the stress spike where
  the screw clamps the plate (the overall SF leaves those cells out), so bar 1 next to the top screw kept
  growing to 44.7 mm. Run 11 had the same bug in a milder form (bar 1 at 15.5 mm with SF 8.5), so it is
  heavier than it needs to be. Runs 12b and 11b have the fix.
- **Run 12b counts the print layers but not buckling, run 11b the other way round**: run 12b's long lower
  arm is 5.4 mm thick and would buckle under a knock; run 11b sizes both long arms for buckling (8.8 and
  10.7 mm) but printed with the plate on the bed it reaches only SF 2.7. A run with both is next.
- Runs 1 to 5 only have small voxel previews, so the gallery starts at run 6, where the surface is smooth
  and the stress is drawn on the real shape.

The full text output of every run (what was run, the per-bar sizes and stresses, the screw loads) is in
[`data/`](data/); the command that made a run is on its first lines.

## Run 6

Round bars with 3 mm fillets, bends rounded into arcs, hole rims rounded. 73.8 cm³, closed mesh of 489k triangles.

| Isometric | From the side | From above |
|---|---|---|
| ![run 6 down, isometric](run6-down-iso.jpg) | ![run 6 down, side view](run6-down-side.jpg) | ![run 6 down, from above](run6-down-top.jpg) |
| ![run 6 side load, isometric](run6-side-iso.jpg) | ![run 6 side load, side view](run6-side-side.jpg) | ![run 6 side load, from above](run6-side-top.jpg) |

Top row: 50 N down (peak 6.20 MPa). Bottom row: 15 N sideways (peak 3.12 MPa).

## Run 7

Every bar sized both ways until it just passes SF 4; no bar thinner than 5 mm. 58.5 cm³, a fifth lighter than run 6.

| Isometric | From the side | From above |
|---|---|---|
| ![run 7 down, isometric](run7-down-iso.jpg) | ![run 7 down, side view](run7-down-side.jpg) | ![run 7 down, from above](run7-down-top.jpg) |
| ![run 7 side load, isometric](run7-side-iso.jpg) | ![run 7 side load, side view](run7-side-side.jpg) | ![run 7 side load, from above](run7-side-top.jpg) |

Top row: 50 N down (peak 10.88 MPa). Bottom row: 15 N sideways (peak 6.93 MPa).

## Run 8

The full wall plate becomes a 5 mm frame: pads round the screws and the bar roots, strips between them (21.6 mm
wide, sized too). 45.6 cm³ / 57.9 g. The hot spots next to the screw pads are the plate bending between the
screws (partly an artefact of how sharp the model makes the edge of the clamped zone).

| Isometric | From the side | From above |
|---|---|---|
| ![run 8 down, isometric](run8-down-iso.jpg) | ![run 8 down, side view](run8-down-side.jpg) | ![run 8 down, from above](run8-down-top.jpg) |
| ![run 8 side load, isometric](run8-side-iso.jpg) | ![run 8 side load, side view](run8-side-side.jpg) | ![run 8 side load, from above](run8-side-top.jpg) |

Top row: 50 N down (peak 11.40 MPa). Bottom row: 15 N sideways (peak 6.95 MPa).

## Run 9

Run 8 with every point along each bar sized on its own. Only two bars taper (bar 2 from 6.8 to 5.0 mm, bar 7
from 5.0 to 6.4 mm); the gain is about 1 % and the tip moves more, so run 8 remains the better one.

| Isometric | From the side | From above |
|---|---|---|
| ![run 9 down, isometric](run9-down-iso.jpg) | ![run 9 down, side view](run9-down-side.jpg) | ![run 9 down, from above](run9-down-top.jpg) |
| ![run 9 side load, isometric](run9-side-iso.jpg) | ![run 9 side load, side view](run9-side-side.jpg) | ![run 9 side load, from above](run9-side-top.jpg) |

Top row: 50 N down (peak 11.56 MPa). Bottom row: 15 N sideways (peak 8.27 MPa).

## Run 10

Run 8's settings, but the wall pushes back where the plate presses on it (frictionless, lifts off where the
plate pulls away), on top of the screws. 9 sizing rounds; the lightest that passes SF 4 is kept.
30.0 cm³ / 38.1 g, closed mesh of 266k triangles. The wall presses on 255 (down) and 208 (side) nodes.

| Isometric | From the side | From above |
|---|---|---|
| ![run 10 down, isometric](run10-down-iso.jpg) | ![run 10 down, side view](run10-down-side.jpg) | ![run 10 down, from above](run10-down-top.jpg) |
| ![run 10 side load, isometric](run10-side-iso.jpg) | ![run 10 side load, side view](run10-side-side.jpg) | ![run 10 side load, from above](run10-side-top.jpg) |

Top row: 50 N down (peak 11.38 MPa). Bottom row: 15 N sideways (peak 9.39 MPa).

## Run 11

Run 10's settings with the real loads. 10 sizing rounds; the lightest that passes SF 4 is kept. 58.3 cm³ / 74.1 g,
strips 27.8 mm. The top screw now pulls 173 N (run 10: 106 N). The ball at the top left is bar 1, too thick
because of the bar-peak bug (see above).

| Isometric | From the side | From above |
|---|---|---|
| ![run 11 side load to +Y, isometric](run11-plus-iso.jpg) | ![run 11 side load to +Y, side view](run11-plus-side.jpg) | ![run 11 side load to +Y, from above](run11-plus-top.jpg) |
| ![run 11 side load to −Y, isometric](run11-minus-iso.jpg) | ![run 11 side load to −Y, side view](run11-minus-side.jpg) | ![run 11 side load to −Y, from above](run11-minus-top.jpg) |

Top row: 75 N down with 22.5 N to +Y (peak 9.13 MPa). Bottom row: 75 N down with 22.5 N to −Y (peak 11.04 MPa).

## Run 12

Run 11 printed with the wall plate on the bed: every cell counts the larger of von Mises and the pull across the
layers times 47/30 (PETG holds 47 MPa along its layers, 30 MPa across them). **Not a valid design**: bar 1, the big
ball at the top left, grew to 44.7 mm because of the bar-peak bug and no round passed.

| Isometric | From the side | From above |
|---|---|---|
| ![run 12 side load to +Y, isometric](run12-plus-iso.jpg) | ![run 12 side load to +Y, side view](run12-plus-side.jpg) | ![run 12 side load to +Y, from above](run12-plus-top.jpg) |
| ![run 12 side load to −Y, isometric](run12-minus-iso.jpg) | ![run 12 side load to −Y, side view](run12-minus-side.jpg) | ![run 12 side load to −Y, from above](run12-minus-top.jpg) |

Top row: 75 N down with 22.5 N to +Y (peak 10.30 MPa). Bottom row: 75 N down with 22.5 N to −Y (peak 10.24 MPa).

## Run 12b

Run 12 with the fix. 9 rounds; 64.3 cm³ / 81.7 g. The stress drawn is the layered one. The same solve compares
the three ways to print it: plate on the bed SF 4.2 with 7 short bits needing support, on its side SF 2.5,
upright SF 3.9 with every bar on supports, so plate on the bed is the one to print. Buckling is not checked.

| Isometric | From the side | From above |
|---|---|---|
| ![run 12b side load to +Y, isometric](run12b-plus-iso.jpg) | ![run 12b side load to +Y, side view](run12b-plus-side.jpg) | ![run 12b side load to +Y, from above](run12b-plus-top.jpg) |
| ![run 12b side load to −Y, isometric](run12b-minus-iso.jpg) | ![run 12b side load to −Y, side view](run12b-minus-side.jpg) | ![run 12b side load to −Y, from above](run12b-minus-top.jpg) |

Top row: 75 N down with 22.5 N to +Y (peak 11.24 MPa). Bottom row: 75 N down with 22.5 N to −Y (peak 11.22 MPa).

## Run 11b

Run 11 with the fix and buckling: every pushed bar is checked with Euler's formula for a round bar (thinnest
diameter, ends free to turn, the safe side) and grows when below SF 4. It passed only in round 10, the last one
allowed, after rounds 2 to 9 went back and forth with one or two bars just short. 63.3 cm³ / 80.4 g. The long
arms are now set by buckling: bar 0 8.8 mm (pushed 70 N, buckles at 282 N), bar 2 10.7 mm (124 N against
495 N). Print layers are not counted.

| Isometric | From the side | From above |
|---|---|---|
| ![run 11b side load to +Y, isometric](run11b-plus-iso.jpg) | ![run 11b side load to +Y, side view](run11b-plus-side.jpg) | ![run 11b side load to +Y, from above](run11b-plus-top.jpg) |
| ![run 11b side load to −Y, isometric](run11b-minus-iso.jpg) | ![run 11b side load to −Y, side view](run11b-minus-side.jpg) | ![run 11b side load to −Y, from above](run11b-minus-top.jpg) |

Top row: 75 N down with 22.5 N to +Y (peak 9.59 MPa). Bottom row: 75 N down with 22.5 N to −Y (peak 10.83 MPa).

## Not shown here

- The stress colours as Blender-ready `.ply` files (6 to 10 MB each) are not in the repository; the tool
  writes them with every `bars=1` and `check=` run.
- The screw pull-out numbers (runs 4 and 5) assumed a full rigid plate; they do not apply to the frame of
  runs 8 and up. The wall plug is the weak point of the whole mounting (top screw about 106 N pull under the
  loads of runs 1 to 10, 173 N under the real loads of runs 11 and up, against 650 N recommended for a
  fischer SX Plus 6 x 30 in concrete).
