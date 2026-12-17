<h1 align="center">Generative Design Engine</h1>

<p align="center">
  <b>Lightweight parts, designed and checked inside SolidCraft.</b><br>
  A plugin that optimises plates, designs bar brackets, checks stress and brings an engineering material library.
</p>

<p align="center">
  <a href="https://github.com/LudaLunizz/Generative-design-plugin-for-SolidCraft/releases/latest"><b>Download</b></a> ·
  <a href="docs/manual/Generative-Design-Engine-Manual.pdf"><b>User manual</b></a> ·
  <a href="#showcase-the-mbb-beam"><b>Showcase</b></a> ·
  <a href="docs/runs/README.md"><b>Run gallery</b></a>
</p>

<p align="center">
  <a href="https://github.com/LudaLunizz/Generative-design-plugin-for-SolidCraft/actions/workflows/ci.yml"><img src="https://github.com/LudaLunizz/Generative-design-plugin-for-SolidCraft/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
</p>

<p align="center">
  <picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/LudaLunizz/Generative-design-plugin-for-SolidCraft/main/docs/showcase/demo-dark.gif"><source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/LudaLunizz/Generative-design-plugin-for-SolidCraft/main/docs/showcase/demo-light.gif"><img src="https://raw.githubusercontent.com/LudaLunizz/Generative-design-plugin-for-SolidCraft/main/docs/showcase/demo-dark.gif" width="100%" alt="Generative Design Engine inside SolidCraft: the ribbon menu, the Optimise plate dialog, an optimised plate, the Optimise block dialog and an optimised 3D block, a bar bracket and a quick-design shelf bracket"></picture>
</p>

> **Third-party project, not affiliated with SolidCraft.** This plugin is made independently by
> LudaLunizz. It is **not** made, endorsed, sponsored or supported by Tangency Labs or the
> SolidCraft maintainers, and it has no official connection to them. It only builds on their
> software: it is an add-on that runs inside SolidCraft through SolidCraft's public plugin
> interface. "SolidCraft" is their name and is used here only to say what the plugin works with.
> Questions and bugs about this plugin belong in this repository, not with the SolidCraft team.

## At a glance

<table>
  <tr>
    <td width="50%" valign="top"><img src="docs/showcase/render-top.jpg" alt="The optimised beam from above"><br><b>Plate optimiser.</b> Give it a plate, a load and a material share; it draws the lightest stiff shape as a sketch and an extrude. Here: the MBB benchmark beam.</td>
    <td width="50%" valign="top"><img src="docs/showcase/render-stress-on-beam.jpg" alt="von Mises stress painted on the beam"><br><b>Stress check.</b> Peak stress, safety factor against the material's strength, pass or fail. Here: the same beam under 500 N.</td>
  </tr>
  <tr>
    <td valign="top"><img src="docs/showcase/bracket-iso.jpg" alt="A wall bracket of round bars"><br><b>Bar-bracket designer.</b> A wall bracket of round bars from the plate to a load pad, every bar sized for strength and buckling.</td>
    <td valign="top"><img src="docs/showcase/cage-iso.jpg" alt="A drive cage with a generated side wall"><br><b>Custom setups.</b> Your own held edges, loads, solid areas and holes. Here: a cage for three drives with a generated side wall.</td>
  </tr>
</table>

A [SolidCraft](https://github.com/tangency-labs/solidcraft) command plugin (`craft:plugin@0.2.0`,
capability `commands@0.2`). Version 0.22.2: an engineering **material library** (32 materials, including 3D printed metals) that becomes
SolidCraft's own physical material cards, a per-body **material report**, a **stress check**
for flat parts, a **plate optimiser** that designs a lightweight plate and draws it as a sketch
and an extrude, a coarse **3D block optimiser** that builds its result as one body of smooth-sided layers, and a **bar-bracket designer** that builds a wall bracket of round bars. Next to the plugin there are six command-line tools (3D stress check,
printed-part stress check, plate refine pass, 3D block optimiser, 3D bracket optimiser, beam optimiser; see below).

> **A design aid, not a certified analysis.** The numbers can be wrong. A qualified person must
> check them before anyone relies on them for a design, manufacturing or safety decision. The
> material values are listed below with their sources: they were checked against public data
> sheets in 0.4.0, but not against the (paywalled) standards themselves.

## Contents

- [Install](#install)
- [Entries](#entries)
- [Showcase: the MBB beam](#showcase-the-mbb-beam)
- [More results](#more-results)
- [From design to print: a screen mount](#from-design-to-print-a-screen-mount)
- [Run gallery: the wall bracket](#run-gallery-the-wall-bracket)
- [How the entries work](#how-the-entries-work)
- [Material library](#material-library-materialslibraryjson)
- [Command-line tools](#command-line-tools-outside-solidcraft)
- [Build and test from source](#build-and-test-from-source)
- [Tested SolidCraft versions](#tested-solidcraft-versions)
- [Hardening notes](#hardening-notes)
- [Credits](#credits) · [License](#license)

## Install

1. Download `gen-design-engine-<version>.zip` from the [latest release](https://github.com/LudaLunizz/Generative-design-plugin-for-SolidCraft/releases/latest)
   (the `.sha256` file next to it holds its checksum).
2. In SolidCraft: **Preferences › Plugins › Install plugin…** and pick the zip. From a script or MCP:
   `plugin.install {"path": ".../gen-design-engine-<version>.zip", "replace": true}`.
3. The entries are on the **Model** tab, in the **Plugins** group, behind three buttons:
   **Generative design**, **Check** and **Materials**.

It needs SolidCraft 0.51.0 or newer (0.45.0 up to plugin 0.17) and is tested with **SolidCraft 0.62.0**
([all tested versions](#tested-solidcraft-versions)). The plugin needs no command groups, folders,
clock or network.

**User manual:** [docs/manual/Generative-Design-Engine-Manual.pdf](docs/manual/Generative-Design-Engine-Manual.pdf)
(source: [HTML](docs/manual/Generative-Design-Engine-Manual.html)), for day-to-day use: install, every
command and field, a worked example, the command-line tools, limits and troubleshooting.

## Entries

| Entry | Effect | What it does |
|---|---|---|
| `quick-design` | edit | The easy way in: what it is (wall bracket or shelf bracket), the weight in kg, the material and how far it sticks out. Picks every other value (safety factor 4 for plastics, 2 for metals, 1.5 for knocks), builds the bracket and says in one line whether it holds. |
| `apply-material` | edit | Creates a library material in the design, with its full engineering card, and assigns it to a body. |
| `material-report` | read | Per body: material, volume, mass, stiffness, strength and the allowable stress at a safety factor. |
| `stress-check` | read | Plane-stress analysis of a flat body: peak von Mises stress, safety factor (pass/fail), largest displacement, heat map. |
| `optimise-plate` | edit | Topology-optimises a flat plate and draws the result as a sketch and an extrude. Supports on edges, boxes, rollers and bolt pins; point, line, bearing and moment loads; optional symmetry, pattern, printing limit, deflection limit and a material comparison. |
| `optimise-block` | edit | Coarse **3D** topology optimisation of a box held on one face and loaded at one point; builds the kept cells as one body (a sketch with smoothed outlines and an extrude per run of equal layers) and stress-checks it as built. |
| `bar-bracket` | edit | Designs a wall bracket of round bars, each sized for strength and Euler buckling, and builds it with screw holes. |
| `materials` | read | Lists the library with its values. |
| `solver-benchmark` | read | Runs the optimiser on a test case and reports the work done (development tool). |

Every entry name starts with `gen-design-engine.` (for example `gen-design-engine.optimise-plate`).
Each edit entry is one undo step. The details are in [How the entries work](#how-the-entries-work).

In SolidCraft (0.51.0 or newer since plugin 0.18): the **Plugins** group on the **Model** tab has three
buttons with drop-down menus:

| Button | Menu |
|---|---|
| **Generative design** | Quick design, Optimise plate, Bar bracket |
| **Check** | Stress check, Solver speed test |
| **Materials** | Apply material, Material report, Material library |

Every entry has its own icon and title, and its dialog opens with a line on what it does. Long dialogs
are split into foldable sections (Optimise plate: Plate, Supports and loads, Goal, Shape rules,
Detail and time, Result), and fields that do not apply are hidden (Setup and Several load cases show
only with load case Custom, Force only without it, Material share only with goal Stiffness). The
load cases have pictures. Quick design, Optimise plate and Bar bracket run as long jobs: a row in
the operations panel with a progress bar and a Cancel button, and no live preview while you type.
Every entry's form uses only fields SolidCraft's dialog can draw (a test checks this). From MCP or a script: `plugin.run` with the entry name.

## Showcase: the MBB beam

<p align="center">
  <img src="docs/showcase/hero.png" alt="MBB half beam designed by optimise-plate in SolidCraft" width="80%"><br>
  <em>The half beam as <code>optimise-plate</code> draws it in SolidCraft.</em>
</p>

**A benchmark with a known answer.** The MBB beam is the standard test of
topology optimisation (Sigmund's "99-line" code, 2001; Andreassen et al.'s "88-line" `top88`, 2011,
doi [10.1007/s00158-010-0594-7](https://doi.org/10.1007/s00158-010-0594-7)). Above: `optimise-plate`
with `load_case` MBB, 300 x 100 x 10 mm aluminium 6061-T6, 240 x 80 cells, filter radius 4 cells,
50 % material, 100 iterations, 1.5 mm corner rounding, then mirrored in SolidCraft into the full
beam on two supports. The plugin lands on the published `top88` results and gives the same design:

| Grid | Plugin compliance | `top88` result | Difference |
|---|---|---|---|
| 60 x 20 (the paper's case, 200 iterations, native build) | 218.558 | 218.587 | 0.013 % |
| 240 x 80 (the picture, 100 iterations, inside SolidCraft) | 209.7133 | 209.7226 | 0.004 % |

<p align="center">
  <img src="docs/showcase/compare-reference-vs-plugin.png" alt="Reference density (top) and the plugin's body (bottom)" width="80%"><br>
  <em>The reference density (top) and the plugin's body (bottom).</em>
</p>

Check it yourself with [numericaltop](https://github.com/LudaLunizz/numericaltop), our separate clean-room
SIMP reference solver (MIT, NumPy + SciPy), which reproduces the published `top88` result for the converged
sensitivity-filter case exactly (216.8137 after 106 iterations):

```bash
pip install https://github.com/LudaLunizz/numericaltop/releases/download/v0.2.0/numericaltop-0.2.0-py3-none-any.whl
numericaltop --nelx 240 --nely 80 --rmin 4 --filter density --tol 0 --maxiter 100 --save out.csv
```

That run gives 209.7310 (0.004 % from `top88`); the 60 x 20 run for 200 iterations gives 219.108 (0.24 %),
because the unconverged density-filter run is sensitive to small differences in the optimality-criteria
bisection. The top half of the picture above was drawn from the earlier reference (see below); the 240 x 80
results agree within 0.004 %.

*Why there is no reference solver in this repo anymore:* `docs/showcase/mbb_reference.py` was written by an
AI coding assistant that had seen the published 88-line code, so it could not be called clean-room. It was
never meant to copy anyone's code and was in use for under 24 hours. It was removed and replaced by
numericaltop 0.2.0, written from scratch in a separate sandbox from the published method only.

*The plugin's own 2D optimiser is clean-room too:* `crates/gde-core/src/topo2d.rs` was rewritten the same way (#243), in
a separate sandbox from its public interface, the method papers and our own research notes, without
opening the old file or the 88/99-line codes. Twelve fixed cases (`examples/refcases.rs`) land within
0.4 % of the earlier version, the largest gap 0.15 %. It is also published on its own, MIT, as
[numericaltopo2d](https://github.com/LudaLunizz/numericaltopo2d).

*So is its MMA:* `crates/gde-core/src/mma.rs` was rewritten the same way (#261), in a separate sandbox
from the published maths and the clean-room Python referee
[numericalmma](https://github.com/LudaLunizz/numericalmma), without opening the old file or any
published MMA code. It solves each subproblem more exactly than the old one, so goal lightest
now gives a slightly lighter design on the reference cantilever (#262).

*And its printing limit:* `crates/gde-core/src/overhang.rs`, the layer filter, was rewritten the same way (#266),
from Langelaar's published maths and the clean-room Python referee
[numericaloverhang](https://github.com/LudaLunizz/numericaloverhang), without opening the old file,
`AMfilter.m` or any port of it. Its printed densities and gradients are the same as before
(`examples/refoverhang.rs` runs the 21 numericaloverhang cases), so no design changes.

### The full beam

Mirrored in SolidCraft into the full 600 mm beam and rendered with SolidCraft's own path tracer as
satin aluminium.

<table>
  <tr>
    <td width="50%"><img src="docs/showcase/render-three-quarter.jpg" alt="Three-quarter view of the full beam"></td>
    <td width="50%"><img src="docs/showcase/render-close-middle.jpg" alt="Close-up of the middle: the arch under the load point"></td>
  </tr>
  <tr>
    <td><img src="docs/showcase/render-close-end.jpg" alt="Close-up of an end, where the support sits"></td>
    <td><img src="docs/showcase/render-underside.jpg" alt="From below"></td>
  </tr>
</table>

### Stress test

The SolidCraft body (exported as STL) checked in plane stress
on a 0.5 mm grid: half beam with exact symmetry, 500 N at mid-span on a 10 mm pad, 10 mm end
supports, aluminium 6061-T6. Peak von Mises away from the pads **5.4 MPa** (safety factor **44**
on the 240 MPa minimum yield), 14.4 MPa right at the pads, mid-span moves 61 µm; first yield at
about 22 kN. The members are used evenly: tension (blue) in the bottom chord and the diagonals
that run down to it, compression (red) in the top chord and the arch under the load. Solver check
on a solid bar of the same size: within 6 % (stress) and 4 % (deflection) of beam theory. This is
a flat (2D) check; buckling is checked separately below.

![The von Mises stress painted on the 3D beam](docs/showcase/render-stress-on-beam.jpg)

| von Mises stress | Tension (blue) and compression (red) | Deformed shape, magnified 100 times |
|---|---|---|
| ![von Mises stress of the MBB beam](docs/showcase/stress-von-mises.png) | ![Tension and compression in the MBB beam](docs/showcase/stress-tension-compression.png) | ![Deformed shape of the MBB beam, magnified 100 times](docs/showcase/stress-deformed.png) |

Re-run: export the body as STL, then `python3 docs/showcase/stress_beam.py beam.stl out/` (needs
numpy, scipy, pillow and matplotlib).

### Buckling check

A linear buckling analysis of the same body: in the plane
(plane stress with the geometric stiffness) and sideways, out of the plate (a thick-plate model
loaded with the same stresses), the beam ends held upright. Both models match Euler's formula
within 0.1 % on a pinned 200 x 10 x 10 mm strut; 1.0 mm and 0.5 mm grids give the same numbers.

| What buckles | Load | Times 500 N |
|---|---|---|
| Members bending within the plate | 454 kN | 908 |
| The whole beam tipping sideways, load pad free to slide sideways | **10.3 kN** | **21** |
| Sideways, load pad held sideways | 56 kN | 113 |
| (for comparison) first yield, from the stress test | about 22 kN | about 44 |

The thin members do not buckle on their own. What fails first is the whole beam tipping sideways
(lateral-torsional buckling), at about 10 kN, before the metal yields, unless whatever presses on
the middle also holds it sideways. These are loads for perfect geometry: a real beam with small
imperfections buckles somewhat earlier.

| Sideways, load pad free (the one that decides) | Sideways, load pad held | In the plane |
|---|---|---|
| ![Sideways buckling mode with the load pad free](docs/showcase/buckling-sideways.png) | ![Sideways buckling mode with the load pad held](docs/showcase/buckling-sideways-load-held.png) | ![In-plane buckling mode](docs/showcase/buckling-in-plane.png) |

Re-run: `python3 docs/showcase/buckle_beam.py beam.stl out/ 0.5` (cell size in mm; same packages).

## More results

**Bar bracket.** A wall bracket of round bars from `bar-bracket`: bars from the plate to the load
pad, sized for strength and buckling, with countersunk screw holes.

| | |
|---|---|
| ![Wall bracket of round bars, isometric view](docs/showcase/bracket-iso.jpg) | ![The same bracket from the side](docs/showcase/bracket-side.jpg) |

**A cage with a generated wall, and a custom plate.** `optimise-plate` with a custom setup: you
give the held edges, the loads, the areas that must stay solid and the holes.

| | |
|---|---|
| ![Drive cage with a generated side wall](docs/showcase/cage-iso.jpg) | ![Plate designed from a custom setup](docs/showcase/custom-plate.jpg) |
| A cage for three drives with a generated side wall: windows, screw holes, shelf ends and three pins that hold up a graphics card. | A plate from a custom setup (own outline, hole and load). |

**Refine pass.** The same plate from `optimise-plate` inside SolidCraft (left) and after
`plate_refine`, which redoes it finer and rounder on the GPU (right): 200 x 100 mm PETG at
480 x 240 cells, settled after 1,340 iterations, 104.4 g.

| `optimise-plate` | after `plate_refine` |
|---|---|
| ![Plate from optimise-plate](docs/showcase/refine-before.png) | ![The same plate after the refine pass](docs/showcase/refine-settled.png) |

## From design to print: a screen mount

A wall mount for a screen, designed in SolidCraft, its foot stress-checked with the
[`stress3d`](#command-line-tools-outside-solidcraft) tool (PETG: 15 N of screen weight and a
20 N poke at the screen edge; the hottest spot is 1.64 MPa against PETG's long-term limit of
about 10 MPa), then printed and hung on the wall.

<p align="center">
  <img src="docs/showcase/screenmount.gif" width="80%" alt="Screen mount: the design in SolidCraft, the stress heat map of the foot, the wall plate on the printer bed, the printed foot, the screen on the foot and the mount on the wall">
</p>

## Run gallery: the wall bracket

What the 3D tools produce, from the wall-bracket runs of `eso3d` (50 N down + 15 N sideways at the tip,
PETG, safety factor 4): run 6 (round bars, 94 g) and run 10 (sized bars on a slim frame, the wall pushing back, 38 g). Colours are
von Mises stress, scaled to each picture's own peak.

| Run 6, 73.8 cm³, SF 7.6 / 15.0 | Run 10, 30.0 cm³, SF 4.1 / 5.0 |
|---|---|
| ![run 6, stress under 50 N down](docs/runs/run6-down-iso.jpg) | ![run 10, stress under 50 N down](docs/runs/run10-down-iso.jpg) |

All views of runs 6 to 11b, the numbers of runs 1 to 11b and the raw reports are in
[docs/runs](docs/runs/README.md).

## How the entries work

In full:

- **`gen-design-engine.apply-material`** (edit). Creates the chosen library material in the design (once, with its full engineering card) and assigns it to a body (empty = every body; scripts may pass a `bodies` list). One undo step.
- **`gen-design-engine.material-report`** (read). Per body: material, volume, mass, stiffness, yield/tensile strength and the allowable stress at a safety factor.
- **`gen-design-engine.stress-check`** (read). Plane-stress analysis of a flat body: fixed faces, load faces and a force in N; gives peak von Mises stress and where, the safety factor against the material's strength (pass/fail), the largest displacement, and a text heat map.
- **`gen-design-engine.optimise-plate`** (edit). Topology-optimises a flat plate (cantilever, MBB half beam, or a custom setup of held edges or boxes, rollers, bolt pins, point, line, bearing and moment loads in up to 4 load cases, solid areas and holes) for stiffness at a chosen material share (several load cases: their sum or the worst one), or for the least material under yield / safety factor (goal lightest), then draws the result as a sketch of closed outlines and extrudes it into a new body with the chosen library material. One undo step. Optional symmetry planes and an optional printing limit (build direction, 45 degree overhangs). Optional pattern (equal sections), deflection limit and a comparison of the drawn shape in every library material. Reports mass, outlines, holes, a rough load-point deflection and a strength estimate (safety factor against yield).
- **`gen-design-engine.optimise-block`** (edit). Coarse 3D topology optimisation (`crates/gde-core/src/topo3d.rs`): the box is cut into cube cells (the longest side gets `cells`, a thin side gets smaller cells: at least 4 from the held face across, 2 the other ways), the cells within about one cell of the load point are held solid, and SIMP with a density filter, optimality criteria and a smoothed Heaviside step that sharpens during the run finds the stiffest layout at the material share, every analysis on the 3D multigrid solver (`crates/gde-core/src/stress3d.rs`). Cells above 0.5 are kept when they join the held face through shared faces; where two pieces would meet only at an edge or a corner a cell is added (a CAD body cannot touch itself at a line or a point). Each run of equal layers becomes a sketch on the XY plane at its height and an extrude, the first a new body and the rest joined to every body they touch (a first layer in separate pieces joins up higher; pieces that never join get the material too and a warning). The layer outlines are smoothed as the plate's are (`crates/gde-core/src/outline.rs`: the edge where the run's mean density crosses 0.5, Taubin smoothing, splines; straight only along the box sides), so the sides are round and the steps between layers stay, with the library material, in one undo step. A voxel stress solve of the cells before smoothing gives the safety factor away from the load and the support. Smooth all round only through the `topo3d` tool (a plugin cannot hand SolidCraft a mesh). **Printed on** (`build_plate`, none by default) names the face on the printer's build plate: the plate optimiser's layer filter (`crates/gde-core/src/overhang.rs`, after Langelaar), extended to 3D, then sits after the projection, so a cell prints only as dense as the densest of the five cells under it (straight below and its four side neighbours: no wall leans more than 45 degrees from the print direction in any direction, a diagonal lean is held to about 35) and nothing floats. The cells at the load go through the filter too, so the optimiser builds their support; with a plate set, only cells the filter prints are built, and a cell added to close an edge contact is one that rests on material. The reply's `overhang.unsupported_cells` counts built cells with nothing under them (0 in the tests; measured 0 on the default block for bottom, top, front and left; a cell added to close an edge contact that cannot rest on anything gets a column of cells down to material). **More loads** (`more_loads`, `X:Y:Z:FX:FY:FZ` per load, split by `;`, up to 3) adds load cases, each acting on its own as in the plate optimiser: one solve per case each iteration, the sum of the compliances minimised, the cells at every load point held; the check solves each case and reports the worst, with each case in `summary.load_cases`. Measured on the default block with a second case of 300 N sideways at the top front edge, mid-length: 32 s instead of 16, the open frame closes into a front wall, 1 closed body in SolidCraft 0.62 (both builds; printed from the bottom, 0 unsupported cells). **Fuel**: SolidCraft gives one plugin call 1e11 fuel; the entry estimates its run first (`block_fuel`: 85 000 x cells^1.41 per iteration and load case, plus a tenth and 4 iterations for the check and build, fitted to `usage.fuel_consumed` measured on SolidCraft 0.62: 0.16e9 per iteration at 288 cells, 0.77e9 at 640, 1.39e9 at 972; a second load case 2.1 times one) and refuses a run over 0.9e11 at once (`too_much`) with the `topo3d` command for the same settings, instead of running out of fuel after about 8 s. The defaults (2,304 cells, 60 iterations) are over it, 16 cells x 60 iterations fit. **Calculate outside SolidCraft** (`outside`) gives that command for any size without calculating.
- **`gen-design-engine.bar-bracket`** (edit). Designs a wall bracket of round bars: a ground structure of candidate bars from the plate to a load pad, a minimum-compliance layout over the load cases (down with the side load both ways, times a knock factor), every kept bar sized for strength (with the print layers) and Euler buckling, never under the thinnest printable bar. The bars are first sized one by one to their own force (fully stressed design); with `sizing` set to `gradient` (the default) a second pass then minimises the bar volume with a strength and an Euler buckling constraint per bar and load case, counting the load that moves between bars when one gets thinner (adjoint sensitivities, convex approximation), and keeps its result only when every limit holds and it is lighter. The result reports the sizing used and the saving. Bars that cross become a joint (both split there); bars that meet differ in diameter by at least 0.1 mm (rounded up). Builds plate, countersunk screw holes, pad, bars (cylinders, ends run into plate and pad) and ball joints with the library material, in one undo step. A big bracket that would run past SolidCraft's 30 s plugin limit comes back partly as separate bodies with a ready `combine` (one `solid.combine` makes one body). Reports every bar's force, diameter and safety factors. The plate, pad and joints are not checked: run a 3D check on the exported STL.
- **`gen-design-engine.materials`** (read). Lists the library with its values. Runs no app commands.
- **`gen-design-engine.solver-benchmark`** (read). Runs the 2D SIMP optimiser on a test case and reports the work done (development tool).

### Stress check

- Faces: a face name as `model.faces` lists it (`F1:-x`, `F2:bore:side:0`), its number, or a
  side of the part (`-x`, `+y`, ...); several with commas. Supports can be holes (cylinder faces
  through the thickness) or flat side faces.
- The plate's plane is across its thinnest direction unless chosen. The force's part through
  the plate is ignored, with a warning: bending out of the plane is not covered.
- Checked against beam theory: a 100 x 10 x 5 mm aluminium cantilever under 100 N gives a tip
  deflection of 1.170 mm (theory 1.17) and a peak of 119.5 MPa (theory 120) in SolidCraft 0.48.
- Clamped edges: where a flat support meets a free edge (the corners of a clamped edge) the stress
  is singular, so the surface peak there grows with every finer grid (that cantilever: 118.5, 123.4,
  125.9, 139.9 MPa at 120, 200, 240, 400 cells). The verdict's peak is read beyond r and 2r of those
  corners and extrapolated back to them, 2 P(r) - P(2r), with r = 0.6 x the support face's length in
  the plane (6 mm here, as in hot-spot methods): 118.4, 119.0, 119.5, 119.2 MPa at the same grids.
  The singular value stays in the reply as `singular_peak_mpa`, and `peak_read` says how the peak
  was read. A support on a hole keeps the plain surface peak (the concentration beside a pin hole is
  real).
- Limits: linear elastic, small deflections, rigid supports, the load spread evenly (on a hole: over the side a pin bears on); flat parts
  of one thickness (it warns when the outline changes through the thickness or the part is
  thick); peaks at sharp inside corners grow with finer grids (it warns; round the corner, or
  judge by the 99th percentile it also reports). A design check, not a certified analysis.
- `verify` (off by default; needs a resolution of 20 or more) solves the same case again at half the resolution. The reply's
  `verification` says `converged` only when the largest displacement moves at most 2 % and the peak
  stress at most 5 % between the two; otherwise `unverifiable`, with the reason, and the verdict is
  "Not checked" (no pass, no fail). It costs about a quarter of the first solve. Example: the
  cantilever above settles at 120 cells and finer (peak change 4.0 %, 1.5 %, 0.9 %, 0.2 % at 120,
  200, 240, 400 cells), not at 40 or 80 cells, where the displacement still moves more than 2 %.
  (Before the clamped-edge peak was extrapolated, it never settled: the singular corner value grew.)
- `cycling` (since 0.15, default `none`) adds a fatigue check: `pulsating` (the load goes from 0
  to the full force and back) or `reversed` (the full force one way, then the other). The peak
  gives the stress amplitude and mean (pulsating: half the peak each; reversed: the whole peak, no
  mean), and the Goodman line with tensile mean stress only gives the safety factor:
  1 / (amplitude / endurance limit + mean / tensile strength). Von Mises has no sign, so the mean
  counts as tensile (conservative). The reply's `fatigue` holds the numbers, and the verdict needs
  this safety factor too. The endurance limit comes from the material's `fatigue` field in the
  library (not part of SolidCraft's card). For now only the eight wrought steels have one: 0.5 x
  tensile strength at 1e6 cycles, the approximation COMSOL's Fatigue Module uses for steel with no
  S-N data. Every other material (aluminium, titanium, printed metals, maraging steel, every
  plastic) has no fatigue data: with cycling on, the verdict is "Not checked" and there is no pass.
  Printed plastics need your own test coupons. Not covered: notch, surface, size and reliability
  factors, printed-metal roughness and porosity, finite life (Basquin) and cycle counting.
  Research: `Fatigue for Generative Design - Goodman, Basquin and Endurance Limits, November 2026`.

### Plate optimiser

- Input: width, height, thickness, material, load case, force, material share (0.1 to 0.9), grid
  cells across the width (20 to 240), design iterations (10 to 150) and the smallest member (in
  cells). The grid is capped at 30,000 cells, and cells times iterations at 2.4 million, so a run
  stays inside SolidCraft's 1e11 fuel and 30 s (240 x 120 cells take about 80 iterations, 4.8 s;
  160 x 80 cells take 150 iterations, 3 s). The cell counts are rounded to a multiple of 4 (8 or
  16 for tall plates) so the multigrid solver can coarsen the grid; the reply and a warning give
  the height actually used. Plates that are too tall and narrow for that are refused.
- The shape comes from 2D SIMP optimisation (density filter, optimality criteria, multigrid
  solver). Cells above 0.5 density are material; only material joined to the fixed edge is kept;
  diagonal-only contacts are closed. Since 0.5 the outline is **smooth**: each boundary point is
  placed where the density crosses 0.5 between two cells (as in marching squares), the loop is
  smoothed with Taubin's method (it removes the stair steps without shrinking the part), and drawn
  as fit-point splines. Points on the plate's own edges stay pinned, so the fixed edge, the load and
  support edges stay straight lines in place; holes are closed splines. If smoothing would make two
  outlines touch, a gentler pass is used (down to the plain stair-step midpoints).
- It is checked in SolidCraft: the extruded solid has the same volume as the optimiser's own area,
  and one undo removes sketch, body and material assignment.
- **Supports and loads of a custom setup** (since 0.17), in mm from the plate's lower-left corner,
  N and N mm; several items of one kind are joined with commas (`pin=40:12:6:3, 120:12:6:3`):

  | Item | What it does |
  |---|---|
  | `fixed=left` or `fixed=x0:y0:x1:y1` | Held in both directions: a whole edge, or the grid nodes in a box (half a cell of slack, so a box drawn on an edge catches it): part of an edge, a face patch. |
  | `roller=bottom` or `roller=x0:y0:x1:y1:y` | Held one way only, free to slide the other (a frictionless support): on an edge across it (`bottom` holds y), in a box the direction named last. The supports together must hold x and y at two places or more, or the plate could slide or turn (refused). |
  | `pin=x:y:d:ring` | A bolt hole of diameter d, its rim held (a pin support), the ring kept solid. |
  | `load=x:y:fx:fy` | A force on the nearest grid node (a point load). |
  | `line=x0:y0:x1:y1:fx:fy` | The force spread along a line, each node taking the length halfway to its neighbours (a load over a face or an edge); the cells at the line stay solid as a load pad. |
  | `bearing=x:y:d:ring:fx:fy` | A pin pushing in a hole: the force on the half of the rim it points to, most at the middle (cosine spread). |
  | `moment=x:y:d:ring:M` | A turning moment, counter-clockwise positive, as forces round the hole's rim about the rim's centre, so they add up to the moment and to no net force (a shaft or a lever). |
  | `keep=x0:y0:x1:y1`, `hole=x:y:d:ring` | Solid areas, and empty holes with a solid ring (as before). |

  `|` starts the next load case in `load`, `line`, `bearing` and `moment` (`moment= | 120:48:12:4:20000`
  puts a moment in load case 2). A load spread along a line or a rim is not a point: its cells are not
  left out of the stress, as a point load's are. A load case with only a moment has no deflection (no
  force to weigh one with) and no deflection limit. Hole items need at least two cells across.
  Commercial generative design tools have the same kinds (Fusion: fixed, pin, frictionless; force,
  bearing load, moment).
- **Pattern** (`repeat_x`, `repeat_y`, since 0.17): the shape is made of that many equal sections
  along the width and the height (1 to 8 each), as the pattern repetition of other generative design
  tools: for parts made in a row, or for a uniform look. The design cells of all sections share one
  shape, through the density filter (the filtered field is averaged over the sections, and the
  gradients through it), so the sections stay exactly equal (tested with optimality criteria, the
  worst case and goal lightest, with and without a mirror). The setup's keep areas, holes and rings
  are not repeated: put them in every section yourself if they should repeat (a warning says when
  they differ). The cells across are moved to the nearest count whose grid divides into the
  sections (a warning gives it). Not along the build direction (refused: each section would rest on
  the one below). A pattern constrains the design: with supports that sit at different places in the
  sections, it needs more iterations to settle (a 160 x 80 plate on two pins in different spots: 100
  iterations, where 30 were enough without the pattern).
- **Deflection limit** (`max_deflection_mm`, since 0.17; 0 = none): with goal lightest, the
  optimiser keeps the load-weighted deflection of every load case under it, as an extra MMA
  constraint per load case (a case's compliance over its total force is that deflection; for one
  point load, how far the load point moves along the force). It is checked on the drawn designs as
  the stress is: the lightest that holds both limits is drawn. Tested: a cantilever limited to 60 % of
  its free compliance ends at or under the limit with more material. With goal stiffness it is only
  checked (`deflection_limit.passes`, and per load case `deflection_passes`). Like the other
  numbers, it is on the optimiser's grid.
- **Material comparison** (`compare_materials`, since 0.17): the reply's `material_options` lists
  the drawn shape in every library material with a density, stiffness and strength: mass,
  deflection (it goes with 1 / Young's modulus; Poisson's ratio taken as the same), safety factor
  (in-plane stress under loads given in newtons does not depend on the modulus), whether it holds
  the safety factor and the deflection limit, and the thickness that would reach the safety factor.
  The lightest that pass come first. As the outcome explorer of other tools, but for one shape: with
  goal stiffness the shape is the same in any material; with goal lightest another material's stress
  limit would give another shape, so run it again in the material you pick.
- **Load cases** (since 0.16): in a custom setup, `|` in `load=` starts the next load case, which
  acts on its own (up to 4: `load=120:60:0:-500 | 120:0:0:500`). With `goal` stiffness, `combine`
  is `sum` (the default: their compliances added, optimality criteria) or `worst` (the worst case
  made as stiff as possible: MMA in its min-max form, a_i = 1, no extra variable). The reply's
  `load_cases` gives every case's deflection and safety factor, and the strength estimate reports
  the case with the lowest. Research: `Weighted-Sum versus Worst-Case Multi-Load SIMP on GPU,
  November 2026` (weighted sum is the default but not risk-averse; both need one solve per case).
- **Goal lightest** (`goal`, since 0.16): the least material whose von Mises stress stays under
  yield (or tensile strength) / `safety_factor` in every load case; `volume_share` is not used.
  One p-norm of the relaxed cell stresses per load case (P = 8, qp-relaxation q = 0.5, penalty 3
  from the start), scaled to the true peak every 10 iterations (Le et al. 2010), aimed 3 % under
  the limit, MMA with a move limit of 0.05 (0.02 once the projection is on, or while the peak is
  over 1.2 times the limit, after Norato et al.), and Heaviside projection raised smoothly to 6.
  The cells at a point load or point support are left out of the stress and kept solid (a small
  load pad). MMA is `crates/gde-core/src/mma.rs`, a clean-room rewrite (#261) from Svanberg's published maths
  and the clean-room referee [numericalmma](https://github.com/LudaLunizz/numericalmma) (no published MMA code used): its subproblem
  is solved through the dual to 1e-14, and its seven cases match numericalmma per call to about 1e-13
  (`crates/gde-core/examples/refmma.rs`); it reproduces the note's two-sphere example and a min-max case, and the stress gradient (explicit
  and adjoint part) matches finite differences on two load cases.
  **The drawn part is checked, not the optimiser's grey field.** The run keeps its design every 5
  iterations over its second half; each is cut at 0.5, 0.4 and 0.3, cleaned up and rounded exactly as
  it will be drawn, and solved in every load case. The lightest one that holds the limit on the grid
  is drawn (`goal.drawn_from_iteration`, `goal.density_cut`, `goal.holds_limit_on_grid`); a design
  that lost a load point is never counted. If none holds, the strongest is drawn and a warning says
  so. Why: stress-constrained optimisation is not convex, and the run can end worse than an earlier
  design; and the stress of a grey design understates the stress of its black-and-white cut (one MBB
  plate held the limit in the optimiser and read safety factor 0.61 once drawn). Tuning alone did
  not fix this (28 Nov): step-wise or doubling projection made the stress jump 50 to 80 % per step,
  a move limit of 0.1 collapsed designs, and a running correction from the drawn part overshot.
  Test matrix of 28 Nov (native, aluminium; safety factor of the drawn part on the grid):

  | Case | Share | SF drawn (asked) |
  |---|---|---|
  | cantilever 120 x 60 x 8, 1500 N, 60 cells, 70 it | 0.21 | 2.02 (2) |
  | same, 80 cells, 150 it | 0.21 | 2.11 (2) |
  | same, 60 cells, 60 it | 0.25 | 2.23 (2) |
  | same, SF 3 | 0.31 | 3.22 (3) |
  | same, SF 1.5 | 0.18 | 1.60 (1.5) |
  | same, 4 mm fillets | 0.35 | 2.02 (2) |
  | cantilever 200 x 100 x 8, 1500 N, 120 cells, 79 it | 0.18 | 2.13 (2) |
  | cantilever 120 x 60 x 8, 4000 N, 40 cells, 90 it | 0.74 | 2.13 (2) |
  | same, 60 cells | 0.61 | 2.07 (2) |
  | MBB 150 x 60 x 6, 1000 N, 80 cells, 100 it | 0.20 | 2.01 (2) |
  | MBB, 2 mm / 4 mm fillets | 0.23 / 0.28 | 2.00 / 2.02 (2) |
  | 2 load cases 120 x 60, 60 cells, 80 it | 0.11 | 2.60 (2) |
  | post 100 x 100 x 5, side load 300 N, 60 cells, 80 it | 0.05 | 2.05 (2) |

  In SolidCraft 0.51.1 (optimised tier) a 200 x 100 x 8 mm cantilever with 1500 N: 120 cells x 75
  iterations, 4.9 s, 15 % of the plate, SF 2.09; 80 cells x 150 iterations, SF 2.22. The check is on
  the optimiser's grid (cell-centre stress, away from point loads and supports): run `stress-check`
  on the drawn body before relying on it. Needs at least 60 iterations. Research: `Stress-Constrained
  SIMP with p-Norm and MMA in WASM, November 2026` and `Multi-Load and Stress Constraints with MMA,
  November 2026`.
- **Work limit with load cases and goal lightest**: each load case counts once per iteration for a
  single case, twice with the sum of several, three times with the worst case and four times with
  goal lightest (plus iterations / 12 + 2 iterations for checking the run's designs). Measured in
  SolidCraft on 28 Nov (optimised tier): lightest 120 cells x 75, 100 x 100 and 80 x 150 fit the
  1e11 fuel (an earlier 120 x 107 did not); three cases worst-case 160 x 20, and summed 160 x 31 and
  240 x 13, fit.
- **Symmetry** (`symmetry`, since 0.11): `left-right`, `top-bottom` or `both` keeps the shape
  mirrored about the middle of the plate whatever the loads, as the symmetry planes of other
  generative design tools. The optimiser averages each cell's sensitivity with its mirror images,
  so every update stays symmetric (tested on a cantilever loaded at one end only). Keep areas and
  holes of a custom setup are not mirrored.
- **Printing limit** (`build_direction`, since 0.13): `up`, `down`, `left` or `right` is the way
  the part grows from its baseplate when it is printed standing in the sketch plane (`up`: baseplate
  along the bottom edge; `left`: along the right edge). No wall then leans more than 45 degrees from
  that direction and nothing floats, on the engine's square cells. It is a layer-by-layer filter
  after Langelaar (2016): in each layer a cell can only be as dense as the densest of the three
  cells under it (smooth maximum and minimum, so there is a gradient), swept from the baseplate up
  inside every iteration and differentiated exactly (adjoint sweep, checked against finite
  differences). It sits after the projection and before the stiffness, so the optimiser designs
  the part as printed; void cells count as empty and a passive pad as solid support. Why this and
  not a gradient-form constraint (Kumar and Fernandez, Qian): those need a general constraint
  optimiser (MMA, which the engine does not have), and their authors say they do not guarantee a
  self-supporting part; the filter needs no extra constraint and does. Measured on the default
  cantilever (80 x 40 cells, 60 iterations, native): free 87.9, `up` or `down` 113.5 and 114.2
  (the load hangs from the fixed edge, so the arms must climb), `left` 88.2, `right` 89.1
  (compliance, grid units); the free design needs support for 70 cells in the up direction, the
  constrained one for 0. Cost: 1.5 to 1.7 times the run time. Limits: 45 degrees only (other angles
  need non-square cells), no mirror plane across the build direction (refused), and the reply's
  `overhang.unsupported_cells` is counted on the grid before the outline is smoothed, so fillets
  (`round_mm`) and smoothing can leave a few (a warning says so). Printing orientation also
  changes strength (layers are weaker across), which this does not model. Research:
  `Overhang and Build-Direction Constraint in the Optimiser, November 2026`.
- **Strength estimate** (since 0.11): the reply gives the peak and 99th-percentile von Mises
  stress of the result for the given force, the safety factor against yield (or tensile strength)
  and whether it reaches `safety_factor` (default 2). Below it, a warning gives the thickness
  that would reach it (in-plane stress goes with 1 / thickness). Cells within 2.5 cells of a point
  load or point support are left out of that peak (there a grid stress only grows with refinement),
  but not hidden: `near_points` gives their own peak, place, safety factor and pass, and `cell_mm`
  gives the cell size both peaks were read at. When the peak next to a point is below the safety
  factor needed, a warning says so and suggests spreading the load or support (a pad or a hole ring)
  and reading it with `stress-check`. If every solid cell is that close to a point, the estimate uses
  those cells and says so (`peak_read`: `near_points_only`). Since 0.15; research: `Stress
  Singularities in Generative Design, November 2026` (ignoring the peaks near loads is not a safe
  rule; give the mesh size with every peak). It is an
  estimate on the optimiser's grid: tested against beam theory within 3 %, but it can differ from
  `stress-check`, which reads round edges at the surface and extrapolates the peak to the corners of a
  held edge (120 x 60 cantilever, 500 N, in SolidCraft 0.48: peak 16.6 MPa here, 13.9 MPa in
  `stress-check`; 99th percentile 10.0 and 9.8 MPa). Run `stress-check` on the new body before
  relying on it. Buckling and manufacturability are
  not checked; the deflection figure is a rough estimate (a force on one grid node).
- The force changes the deflection estimate, not the shape: one linear material and one load.
- **Corner rounding** (`round_mm`, since 0.6): a fillet of that radius where members meet. It
  only adds material (a few per cent), so no member gets thinner; holes narrower than the fillet
  close, except the holes a custom setup asks for (those stay open since 0.10.2). For a finer and rounder result the reply points to the refine pass (`plate_refine`
  below), which runs outside SolidCraft on the GPU.


### Material report

Allowable stress = yield strength / safety factor, or tensile strength / safety factor for
materials without a yield value (the printed plastics). **This is not a stress analysis**: the
report says how much stress a material may take, not how much the part gets.

## Material library (`materials/library.json`)

<details>
<summary><b>All 32 materials</b> (click to open)</summary>

| Id | Material | Values |
|---|---|---|
| `aluminium-6061-t6` | Aluminium 6061-T6 | specification minimums for strength (yield 240, tensile 260 MPa), ASM typical for the rest |
| `aluminium-7075-t6` | Aluminium 7075-T6 | specification minimums for strength (yield 460, tensile 540 MPa), ASM typical for the rest |
| `aluminium-5083-h111` | Aluminium 5083-H111 | specification minimums for strength up to 80 mm (yield 115, tensile 270 MPa), Aluminum Association typical for the rest |
| `steel-s235jr` | Steel S235JR | EN 10025-2 minimums, Eurocode E/nu/density |
| `steel-s355jr` | Steel S355JR | EN 10025-2 minimums, Eurocode E/nu/density |
| `stainless-304` | Stainless steel 304 | ASTM A240 minimum strengths, typical physical values |
| `stainless-316l` | Stainless steel 316L | ASTM A240 minimum strengths, typical physical values |
| `titanium-ti6al4v` | Titanium Ti-6Al-4V | ASTM B348 Grade 5 minimum strengths, typical physical values |
| `pla-printed` | PLA (3D printed, generic) | Prusament PLA data sheet (printed specimens) |
| `petg-printed` | PETG (3D printed, generic) | Prusament PETG data sheet (printed specimens) |
| `abs-printed` | ABS (3D printed, generic) | Bambu Lab ABS data sheet (annealed specimens) |
| `asa-printed` | ASA (3D printed, Bambu Lab) | Bambu Lab ASA data sheet V3.0 (annealed specimens) |
| `paht-cf-printed` | PAHT-CF (3D printed, Bambu Lab) | Bambu Lab PAHT-CF data sheet V3.0 (annealed specimens, dry) |
| `pa12-sls` | Nylon PA12 (SLS printed, generic) | EOS PA 2200 data sheet (laser sintered) |
| `alsi10mg-lpbf-t6` | AlSi10Mg (LPBF printed, T6) | ASTM F3318 T6 minimums (yield 207, tensile 345 MPa), Nikon density |
| `ti6al4v-pbf` | Ti-6Al-4V (powder bed printed) | ASTM F2924 Grade 5 minimums (825 / 895 MPa), wrought physical values |
| `stainless-316l-pbf` | Stainless steel 316L (powder bed printed) | ASTM F3184 conditions A-C minimums (205 / 515 MPa) |
| `inconel-718-pbf` | Inconel 718 (powder bed printed) | ASTM F3055 class D minimums (920 / 1240 MPa, HIP + aged) |
| `stainless-17-4ph-h900` | Stainless steel 17-4 PH (H900) | ASTM A564 / AMS 5643 bar minimums (1170 / 1310 MPa) |
| `stainless-17-4ph-h1025` | Stainless steel 17-4 PH (H1025) | ASTM A564 / AMS 5643 bar minimums (1000 / 1070 MPa) |
| `aluminium-a356-t6` | Aluminium A356-T6 (sand cast) | ASTM B26 minimums (165 / 235 MPa, separately cast bars) |
| `steel-42crmo4-qt` | Steel 42CrMo4 / 4140 (+QT) | ISO 683-2 +QT minimums for 16-40 mm (750 / 1000 MPa), Eurocode E/nu/density |
| `pc-printed` | PC (3D printed, Bambu Lab) | Bambu Lab PC data sheet V2.0 |
| `pa12-mjf` | Nylon PA12 (MJF printed, HP) | HP 3D HR PA 12 data sheet |
| `petg-cf-printed` | PETG-CF (3D printed, Bambu Lab) | Bambu Lab PETG-CF data sheet V2.0 |
| `pla-cf-printed` | PLA-CF (3D printed, Bambu Lab) | Bambu Lab PLA-CF data sheet |
| `steel-1018-cd` | Steel AISI 1018 (cold drawn) | MatWeb typical (370 / 440 MPa; ASTM A108 sets no tensile minimum) |
| `cocrmo-pbf` | Cobalt-chrome CoCrMo (powder bed printed) | ASTM F3213 minimums as quoted (450 / 655 MPa), handbook E and density |
| `maraging-1-2709-aged` | Maraging steel 1.2709 (printed, aged) | EOS MS1 typical after ageing (about 2000 / 2100 MPa), handbook E 180 GPa |
| `peek-450g` | PEEK 450G (moulded) | Victrex PEEK 450G data sheet (yield 98 MPa, 4.0 GPa) |
| `pa6-moulded-conditioned` | Nylon PA6 (moulded, conditioned) | BASF Ultramid B3S, conditioned (yield 45 MPa, 1.2 GPa) |
| `pa66-moulded-conditioned` | Nylon PA66 (moulded, conditioned) | BASF Ultramid A3K, conditioned (yield 50 MPa, 1.1 GPa) |

</details>

The last six (0.11, issue #120) are materials other generative design tools ship (a plain carbon
steel for milling, cobalt-chrome and maraging steel for metal printing, moulded PEEK and nylons)
with numbers from the materials research of 21 Nov 2026. The moulded plastics have no across-layer
values (they have no layers). Nylons are the **conditioned** values (23 °C, 50 % humidity), the
state they reach in service; dry as moulded they are about three times as stiff.

Every property names its source in the card; SolidCraft shows them as "source review required".
**Checked on 19 Nov 2026 (0.4.0):** the metal values against public data sheets (ASM data via
reseller copies, mill data sheets, Eurocode summaries; the standards themselves are paywalled), and
the four plastics replaced by manufacturer data sheets of printed specimens. One correction came
out of it (7075 thermal expansion 23.6, not 23.4). Things to know:

- 6061-T6 and 7075-T6 use guaranteed **specification minimums** for yield and tensile strength
  (since 0.4.1; 0.4.0 had the ASM typical values 276 / 310 and 503 / 572 MPa, which the Aluminum
  Association marks not for design). 6061-T6: 240 / 260 MPa, the extrusion and bar minimum (sheet
  and plate guarantee 240 / 290). 7075-T6: 460 / 540 MPa, plate 6.3-12.5 mm unclad (ASTM
  B209M-14 table 3, Aluminum Association table 11.1, EN 485-2 / 755-2). Thicker plate, clad sheet
  and other forms differ; check the supplier's certificate. No shear strength is listed, because no
  specification guarantees one.
- S355JR tensile is the EN 10025-2 product minimum (470 MPa); Eurocode 3 designs with 490 MPa.
  Yield drops for sections thicker than 16 mm.
- 304 and 316L follow the ASTM/ASM side (density 8000, E 193 GPa); EN 1.4301/1.4404 data sheets
  use slightly different physical values. For 316L, Poisson ratio, conductivity and expansion are
  widely quoted typical values that were not on the ASM sheet.
- Printed plastics are **one brand each** and the Poisson ratios are generic estimates. The ABS
  sheet's specimens were annealed (stronger than ordinary parts), so its in-plane modulus
  (3.8 GPa) is not used; the library has the across-layers 2.96 GPa. Across the layers (Z) the
  datasheets give lower strengths (PLA 38, PETG 30, ABS 32, PA12 42 MPa); the library holds the
  in-plane values, so a part loaded across its layers is weaker than the card says.
- 5083-H111 uses the O/H111 minimums that hold for any thickness up to 80 mm (115 / 270 MPa);
  thin sheet up to 6.3 mm guarantees 125 / 275, plate over 80 mm less.
- PAHT-CF and ASA are Bambu Lab's V3.0 sheets (annealed specimens). Across the layers they give
  PAHT-CF 47 MPa (half of in-plane 92) and ASA 31 MPa. PAHT-CF is the dry value: the sheet has
  no conditioned figures, and nylon that has taken up moisture is weaker.

**Added on 21 Nov 2026 (0.7.0):** the materials that commercial generative design tools ship most
(Fusion, nTop, Ansys) and the library lacked. Things to know:

- The printed metals use the ASTM additive manufacturing standards' **acceptance minimums**
  (F3318, F2924, F3184, F3055). ASTM F3318 itself says its minimums carry no statistical
  significance for design; real parts are usually stronger, but as-built surfaces roughly halve
  fatigue strength. No MMPDS design allowables for printed metals are published yet.
- The standards are paywalled: every minimum was read from an open copy that quotes the table
  (named in each source). E, Poisson ratio and density of the printed metals, Inconel 718, 17-4 PH
  and A356 are typical handbook values that were not re-checked in this round (source
  `handbook-typical`).
- Inconel 718: 920 MPa is the printed (F3055) minimum; 1034 MPa is the wrought bar value.
- The printed plastics hold the in-plane values. Since 0.7.1 each printed plastic also carries its
  across-layer (Z) tensile strength as library data (`across_layers`, same data sheet; not part of
  SolidCraft's card): the `materials` entry shows it as `across_layers_tensile_mpa`, and
  `stress3d_printed` uses it unless `--z-tensile` is given (before: a fixed 30 MPa). Since 0.7.2
  six of them also carry the across-layer modulus (ASA, PAHT-CF, PC, PA12 MJF, PETG-CF, PLA-CF;
  `across_layers_young_modulus_gpa`); PLA, PETG and PA12 SLS sheets give none.

To add or change a material: edit `materials/library.json`, run `cargo xtask build` (it regenerates
`plugin.json`, runs every check and packages the zip), then `tests/cli-test.sh`.

A design material with the same name as a library material but other values is never overwritten:
`apply-material` refuses and says so. The report leaves out strengths when a body's material has
a library name but a different density.

## Command-line tools (outside SolidCraft)

These run natively (no plugin limits on time or memory) and are built with
`cargo build --release --bins`. They are experimental.

| Tool | What it does |
|---|---|
| `stress3d` | 3D voxel stress check of an STL part: majority-vote voxelisation, multigrid-preconditioned CG solve (`--jacobi` for the plain Jacobi solver), von Mises heat maps (PNG) and a report (`report.json`) with the safety factor against a library material. |
| `stress3d_printed` | The same for a **3D-printed** part: solid walls and top/bottom skins around a lighter infill core, with layers along z. Infill stiffness is `infill^exp` (exp 1 = upper bound, exp 2 = lower bound). Walls get a **Tsai-Wu** safety factor over the full stress (Tsai & Wu 1971; in-plane and across-layer strengths from the library, compression taken equal to tension, layer shear = z/√3, so it is von Mises for an isotropic material), short and long term. Stiffness is **transversely isotropic** when the library has the across-layer modulus (or `--z-modulus`): in-layer E from the card, across-layer E from the data sheet, G13 by Saint-Venant's estimate, Poisson ratio taken the same both ways. |
| `plate_refine` | The plate optimiser's **refine pass**: the same optimisation as `optimise-plate` at up to 800 cells across, on the GPU (busy share capped, default 80 %), with members at least `min_member` mm wide and the inside corners rounded (`round`, mm). Writes a script that builds the body in SolidCraft. |
| `eso3d` | 3D **"start with a pyramid and take out what is not needed"** for a wall bracket: a solid frustum on the wall, the voxels with the least stress removed round by round (hard-kill ESO on the 3D solver) with a minimum member size, until a safety factor or a target share is reached. Writes the voxel STL and a smooth STL (blurred arms, exact wall plate and tip pad, volume kept), optionally with countersunk screw holes (`holes=y:z,...`: 4.5 mm, 8.4 mm at 90°). `check=FILE.stl` stress-checks any STL with the same loads. |
| `topo3d` | The `optimise-block` entry outside SolidCraft, for grids too big for a plugin call: the same optimiser and the same build, written as `script.json` (`solidcraft-cli run script.json --save part.sc`), `plate=` sets the build plate and `more=` the further load cases as in the entry, and a build smooth all round: `smooth.stl` (marching tetrahedra around the built cells, the held face pinned flat, 40 Taubin passes; `crates/gde-core/src/mesh3d.rs`) with `smooth-script.json`, which reads it (`file.insert_mesh`) and makes it a solid (`mesh.convert`). Also `density.txt` and `report.json`. Usage at the top of `src/bin/topo3d.rs`. |
| `beam_opt` | Lightest plate-truss for a long cantilever beam: SIMP topology optimisation with a min-member filter, then strut and sideways (lateral-torsional) buckling checks. `cargo xtask beam-script` turns its `design.json` into a SolidCraft script. |

The 3D tools use a geometric multigrid preconditioner (`crates/gde-core/src/mg3d.rs`): Galerkin coarse matrices per
coarse cell, trilinear transfers, damped Jacobi smoothing with the damping set from the largest
eigenvalue of each level, a dense solve at the bottom. It gives the same answers as plain
Jacobi-preconditioned CG (the tests compare them) in far fewer steps. On the wall foot (150,000
voxels of 1.5 mm, PETG) the CG steps drop from about 1,850 to about 90 and the run from 137 s to 39 s;
at 2.5 mm voxels from 14.5 s to 6 s; the printed-part tool at 2 mm from 47 s to 24 s. Grids small
enough for a plain solve (a few thousand free DOFs) skip it, and a grid whose first coarse level
would need more than 4 GB falls back to Jacobi with a warning.

**Refine pass (`plate_refine`).** After a plate from `optimise-plate`, this redoes it finer and
rounder outside SolidCraft's limits. Build it with the GPU feature, run it, then run the script it
writes in the open design (`solidcraft-cli run refine.json`, or the MCP `batch {"path": ...}`):

```bash
cargo build --release --features gpu --bin plate_refine
target/release/plate_refine width=200 height=100 thickness=10 material=petg-printed share=0.4 \
  cells=480 min_member=3 round=4 name="Refined plate" --out refine.json
```

The refine pass runs until the design has settled (each cell changes by less than 1 % in a step;
the limit is 3,000 iterations): the 200 x 100 mm PETG plate at 480 x 240 cells settled after
1,340 iterations in about 3 minutes (104.4 g; at 300 iterations it was 104.4 g too).

The GPU limit (`gpu_max`, default 80) counts the whole GPU, the desktop included. This tool's own
share starts at the limit minus 30 points (the desktop alone reaches about 50-60 % in short
bursts); after every solver step it pauses for a share of the step's time, and where the kernel
reports the GPU's busy share (amdgpu `gpu_busy_percent`) the pauses grow while the total is over
the limit, and the next step waits while the total is within 10 points of it. Measured on an
RX 5700 XT with the desktop running (busy share sampled 10 times a second over the 3-minute run):
the 1-second average never above 67 %; 6 single readings of 1,653 (0.4 %) touched 81-84 %, where a
desktop redraw and a solver step fell together. The desktop alone, over 4 minutes: at most 61 %.

Rounding is a morphological closing (grow by the fillet radius,
then shrink by it) on an exact distance transform (Felzenszwalb and Huttenlocher), so it only adds
material: no member gets thinner, holes narrower than the fillet close.

Usage is in the header comment of each file in `src/bin/`. Example:

```bash
cargo run --release --bin stress3d -- part.stl --material aluminium-6061-t6 \
  --fix zmin --pin z,50,30,4 --case pull:0,0,-200 --voxel 1.5 --out out/
```

The optional **GPU solver** (wgpu, f64 multigrid-preconditioned CG) speeds up `beam_opt`
(`gpu=1`) and needs a GPU with 64-bit float support:
`cargo build --release --features gpu --bins`. Without the feature, or without a suitable GPU,
the CPU solver is used. The plugin's WebAssembly build never uses it.

- Grids under 25,000 cells (`gpu::GPU_MIN_CELLS`) solve on the CPU even with the GPU on: there the
  GPU's fixed cost per solve is larger than the work. Measured with `crates/gde-core/examples/gpu_check` on an
  RX 5700 XT capped at 80 % against one CPU core: 200 x 32 cells 43 ms GPU / 18 ms CPU, 400 x 64
  97 / 96 ms, 800 x 128 306 / 739 ms, 1000 x 160 497 / 1380 ms. `plate_refine` says in its reply
  which one solved.
- `GDE_GPU=<part of the name>` picks a GPU. A GPU named that way that cannot be opened stops the
  tool with the reason (no quiet fall-back to the CPU); without `GDE_GPU` a missing GPU only means
  the CPU solves, with a note.
- A refused GPU allocation is reported as out of GPU memory (a wgpu error scope around the uploads),
  and that solve falls back to the CPU.
- Tested against the CPU: `GDE_GPU=llvmpipe cargo test -p gde-core --features gpu --lib gpu::` runs both GPU
  solvers on Mesa's CPU Vulkan driver (which has 64-bit floats) and compares the displacements
  with the CPU multigrid; CI does the same.

A design from `beam_opt` is a starting point: the plate-truss weight is limited by strut and
lateral-torsional buckling, not by stiffness or strength, and none of this replaces a proper
structural calculation.

## Build and test from source

```bash
rustup target add wasm32-unknown-unknown
cargo install wasm-tools --locked
cargo xtask build       # tests, clippy -D warnings, wasm build, component, dist/*.zip + .sha256
tests/cli-test.sh       # end to end in the installed SolidCraft (headless solidcraft-cli)
cargo xtask ui-test     # the buttons pressed in the real SolidCraft app, on a hidden display
```

The code is a Cargo workspace, split as SolidCraft splits its own: the solver maths is in
`crates/gde-core` (plain numbers in, plain numbers out), and the plugin crate (`src/`) keeps the entries,
their parameters, defaults and refusals, and the SolidCraft commands they send. The command-line tools in
`src/bin/` keep the same line: `eso3d`'s frustum, rounds, meshes, round bars and pictures are
`crates/gde-core/src/eso3d/`, and the tool keeps its keys, checks, run order, reports and SolidCraft script.

`tests/run-all.sh` runs every check in one command (9 stages, `--no-ui` skips the button stage).
`cargo xtask ui-test` starts a hidden headless GNOME Shell and a second SolidCraft in it with scratch
settings and the built package, then clicks every ribbon group, menu row, dialog field, dropdown,
Cancel and Run like a person would. Each result must match a direct call with the same values, and one Undo
must take it back. It never touches your own SolidCraft or shows a window; screenshots go to its
log folder. Needs `gnome-shell` (Linux, GNOME). Install the result as in
[Install](#install), from `dist/gen-design-engine-<version>.zip`.

## Tested SolidCraft versions

| Plugin | SolidCraft | What was run |
|---|---|---|
| 0.22.2 | **0.66.0** | No change in what the plugin does. The printing limit (`crates/gde-core/src/overhang.rs`) is a clean-room rewrite (#266) that gives exactly the same results as before. |
| 0.22.1 | **0.66.0** | Goal lightest and the worst-case combine use a clean-room MMA (#261): it solves each step's subproblem exactly, so goal lightest can come out slightly lighter (the reference cantilever 0.660 instead of 0.678 of the box, #262); everything else is unchanged. |
| 0.22.0 | **0.66.0** | No change in what the plugin does. The 2D optimiser is a clean-room rewrite, its 31 reference cases within 0.4 % of the old one (#245); the build runs with `cargo xtask` like SolidCraft's, on its current plugin API (craft:plugin@0.2.0), with the solver maths in its own crate `crates/gde-core` (#254); the button test is Rust (`cargo xtask ui-test`, #256). `tests/run-all.sh`: all 9 stages. |
| 0.21.0 | **0.62.0** | Optimise block checks the fuel first: a run that will not fit in SolidCraft's 1e11 plugin fuel (the defaults) stops at once with the `topo3d` command for the same settings; new tick box **Calculate outside SolidCraft** (#234). README: demo GIFs at the top, screen mount from design to print (#233, #236, #237). `tests/run-all.sh`: all 9 stages. |
| 0.20.0 | **0.62.0** | Optimise block, round two: smooth layer outlines and `topo3d` smooth all round (#222, #223); **Printed on**, a 45 degree overhang limit for printing without support (#225); **More loads**, up to 3 more load cases, the worst one checked (#227). `tests/run-all.sh`: all 9 stages; `plugin test` 20/20. |
| 0.19.1 | **0.62.0** | Licence housekeeping, the plugin itself is unchanged: `docs/showcase/top88.py` replaced by our own reference solver `mbb_reference.py` (#213), `THIRD-PARTY-NOTICES.txt` for the crates and Rust standard library parts in `plugin.wasm` (#211, #218) and a plain `LICENSE` file (#215), both now in the zip. `tests/run-all.sh`: all 9 stages. |
| 0.19.0 | **0.62.0** | New `optimise-block` entry: coarse 3D topology optimisation of a box (one held side, one load), built as one solid body of stacked layers with the material assigned, plus the native `topo3d` tool that does the same outside SolidCraft and writes a script (#207). `tests/run-all.sh`: all 9 stages (cargo test, clippy, GPU solver, package, `plugin check`, end to end, buttons in the app); `plugin test` 20/20 (new case `optimise-block.json`). |
| 0.18.1 | **0.59.0** | Dependency update only, no behaviour change: serde_json 1.0.157 (RUSTSEC-2026-0649, RUSTSEC-2026-0650). `tests/run-all.sh`: all 9 stages (cargo test, clippy, GPU solver, package, `plugin check`, end to end, buttons in the app); `plugin test` 19/19. |
| 0.18.0 | **0.57.0** | New `quick-design` entry: a wall bracket or a shelf from a weight, a material and a size (#198). Proper UI: own icon per entry, ribbon groups Generative design / Check / Materials, titled dialogs with fields in order under foldable sections, fields hidden or greyed where they do not apply, long runs as jobs with progress and Cancel; needs SolidCraft 0.51.0 (#199). `tests/run-all.sh`: all 8 stages; `plugin test` 19/19. |
| 0.17.1 | **0.55.0** | Internal cleanup only, no behaviour change: `cargo deslopfy` 106 findings to 0 (#194), tests may unwrap/index through `clippy.toml`. `tests/run-all.sh`: all 8 stages; `plugin test` 17/17. |
| 0.17.0 | **0.51.2** | optimise-plate: custom setups take supports in a box, rollers and bolt pins, and loads spread along a line, bearing loads and moments (`|` in every load list); a deflection limit (kept by goal lightest, checked with goal stiffness); a pattern of equal sections; a comparison of the drawn shape in every library material. `tests/run-all.sh`: all 8 stages; `plugin test` 17/17 (new case `optimise-plate-supports-and-spread-loads.json`). |
| 0.16.1 | **0.51.2** | Ten review fixes (#175-#184): stress-check `verify` needs 20 cells or more (it compared the grid with itself at 10); goal lightest skips unconverged solves, reads the near-point peak when that is all there is, and ignores `volume_share`; the Force text says what it really does; the share holds with a mirror and one-sided void cells; `stress3d_printed` mass from the library density; `beam_opt` `jobs=` caps every thread and yield defaults to 240 MPa; `plate_refine` checks `--out` first; `cli-test.sh` always runs `plugin test`. `tests/run-all.sh`: all 8 stages. |
| 0.16.0 | **0.51.1** | optimise-plate: separate load cases in a custom setup (`|` in `load=`; `combine` sum or worst, #171) and `goal` lightest (the least material under yield / safety factor: own MMA, p-norm stress constraint, the drawn part checked, #170). `tests/run-all.sh`: all 8 stages; `solidcraft-cli plugin test --require-cases` on the 16 cases in `plugin-tests/`. |
| 0.15.0 | **0.51.1** | optimise-plate's strength estimate also reports the peak next to point loads and point supports, with the cell size (#165); stress-check gets an optional fatigue check (`cycling`: Goodman against the endurance limit of the wrought steels, #166). `tests/run-all.sh`: all 8 stages; `solidcraft-cli plugin test --require-cases` on the 14 cases in `plugin-tests/`. |
| 0.14.3 | **0.50.0** | The plugin is unchanged; the README (new layout, pictures, install steps) now ships in the zip (#162). `tests/run-all.sh`: all 8 stages; `solidcraft-cli plugin test --require-cases` on the 13 cases in `plugin-tests/`. |
| 0.14.2 | **0.50.0** | The plugin is unchanged; the manual says how to test a changed version with `tests/run-all.sh`, and the README gets the 3D showcase renders. `tests/run-all.sh`: all 8 stages; `solidcraft-cli plugin test --require-cases` on the 13 cases in `plugin-tests/`. |
| 0.14.1 | **0.50.0** | The plugin is unchanged; adds `tests/run-all.sh`, one command that runs every check headless. All 8 stages, including `tests/cli-test.sh` and `solidcraft-cli plugin check`; `plugin test --require-cases` on the 13 cases. |
| 0.14.0 | **0.49.1** | Self-checks, refusal codes, clamped-edge peak. `tests/cli-test.sh`, now also checking the cantilever's extrapolated peak against beam theory; `plugin test --require-cases` on the 13 cases. |
| 0.13.0 | **0.48.1** | Build direction. `tests/cli-test.sh`, now with a build-direction plate: drawn volume equals the optimiser's, at most 2 cells needing support, one undo removes it; `plugin test --require-cases` on the 12 cases. |
| 0.12.0 | **0.47.0** | `tests/cli-test.sh`; the bar bracket now sizes its bars by gradient first, and the run passes with it. |
| 0.11.1 | **0.47.0** | `tests/cli-test.sh`, the bar bracket after its Combine, plus `plugin test --require-cases` on the 11 cases. |
| 0.11.0 | **0.45.0** | `tests/cli-test.sh`: all 32 materials pass SolidCraft's card check and are kept after reopening; optimise-plate's strength estimate compared with stress-check; the bar bracket builds a closed body, every bar at SF 4, one undo removes it; `solidcraft-cli plugin check`. On 0.47.0 its bar bracket fails (the kernel refuses some bar joins, issue #123). |
| 0.10.2, 0.10.1, 0.10.0, 0.9.0, 0.8.0 | 0.45.0 | The same. |
| 0.7.1 | 0.45.0 | The same, without the bar bracket. |
| 0.6.1 | 0.45.0 | Also with `solidcraft-cli plugin check`: no problems. |
| 0.6.0 | 0.45.0, 0.44.1 | Also with corner rounding and the `plate_refine` build script. |
| 0.3.x | 0.43.0 | |

Worst sizes the work limit allows with a build direction (240 x 120 cells, 41 iterations) took 6.7 s
and about 57 % of the fuel in the real host; with the limit lifted, 60 iterations at that size ran
out of fuel, which is why a build direction counts double.

## Hardening notes

- Inputs are hostile: unknown fields, non-objects, bad numbers, empty/duplicate/oversized body
  names are refused with `invalid-input` before any edit. No unwrap/expect/panic/indexing in
  non-test library code (clippy-denied; the command-line tools in `src/bin` and `examples` allow
  indexing and some unwrap); `unsafe` only in the generated WIT bindings.
- Every refusal has one shape, so a script or an agent can act on it: `<what was wrong>. Fix: <what
  to change>. [<code>]`, in the `invalid-input` field failure of the field concerned. Example:
  `volume_share is 0.95, outside 0.1 to 0.9. Fix: set volume_share from 0.1 to 0.9. [out_of_range]`.
  Codes: `out_of_range`, `not_a_choice`, `not_in_library`, `no_such_body`, `missing_values`,
  `bad_text`, `conflict` (fields fine alone that do not fit together), `too_much` (more work, bodies or
  triangles than one call handles), `bad_geometry`, `bad_request`, `no_result`.
- The ranges and choices the engine accepts are the ones `plugin.json` declares: the generator writes
  both `plugin.json` and `src/schema.rs` from one set of field definitions, and a test tries every
  declared bound (just outside refused, the bound itself accepted).
- Host errors pass through unchanged, so SolidCraft rolls the transaction back.
- Cancellation is checked before each edit, and before the long part of the bar bracket and the benchmark.
- Limits: 1e11 fuel, 64 MiB, 30 s (`plugin.json`): inside SolidCraft's default ceilings, so no extra approval.
- `plugin.json` may be up to 64 KiB since SolidCraft 0.45.0 (16 KiB before; the generator and
  `tests/manifest.rs` check it). With 32 materials it is about 29 KiB; the dialog layout (sections, field order, icons) needs 0.51.0.
- The command-line tools refuse an unknown or repeated `key=` (also `plate_refine` since 0.11), so
  a typo never falls back to a default silently.
- eso3d's SolidCraft script (`bars-solidcraft.json`) keeps sweep fit points at least 4 bar radii
  apart (since 0.11): closer points made SolidCraft's sweep fail ("control net doubles back", run
  13c). Run 13c's 13 bars now build into one closed body of 69.9 cm³.
- The component imports only `craft:plugin` interfaces (no WASI); `cargo xtask build` refuses anything else.

## SolidCraft 0.42 notes

- `material.list` and `material.inspect` only read, but 0.42 does not mark them read-only, so a
  read entry may not call them. The report and the stress check therefore take strengths from the
  library (matched by name, checked by density).
- The plugin dialog draws numbers, whole numbers, checkboxes, dropdowns and text only; a list
  field (such as `bodies`) switches Run off. Hence the `body` text field.
- 0.42's `plugin.install` takes only `path`, `replace` and `dry_run`.

## History

0.1.0 (not working): the manifest granted a non-existent command and asked for more than the
host allows; `plugin.wasm` was SolidCraft's sample box component, not this code; `optimize` and
`analyze` returned invented numbers. It stays in the git history.

## Credits

The outline smoothing is written for this plugin from the published methods, not copied from any
program:

- G. Taubin, "A signal processing approach to fair surface design", SIGGRAPH 1995 (the λ|μ
  smoothing used here, λ = 0.5, μ = -0.53).
- M. Desbrun, M. Meyer, P. Schröder, A. H. Barr, "Implicit fairing of irregular meshes using
  diffusion and curvature flow", SIGGRAPH 1999 (the Laplacian smoothing that Blender's Laplacian
  Smooth modifier is based on).

Thanks to the Blender project, whose smoothing tools were the model for this step. Blender's code
is GPL, so none of it is used here; this plugin stays MIT OR Apache-2.0.

[`wit/plugin.wit`](wit/plugin.wit) is SolidCraft's plugin interface (`craft:plugin@0.2.0`), copied
unchanged from SolidCraft's `crates/craft-plugin/wit/plugin.wit`. Copyright (c) 2026 SolidCraft
contributors, MIT OR Apache-2.0, the same licences as this plugin (texts in `LICENSE-MIT` and
`LICENSE-APACHE`).

## License

Dual-licensed, like SolidCraft itself: **MIT OR Apache-2.0**, at your option. See
[`LICENSE`](LICENSE), [`LICENSE-MIT`](LICENSE-MIT) and [`LICENSE-APACHE`](LICENSE-APACHE). Copyright (c) 2026 LudaLunizz.
The software is provided "as is", without warranty of any kind; see both licences.
The third-party crates compiled into the plugin, with their copyright lines and the MIT notice, are in
[`THIRD-PARTY-NOTICES.txt`](THIRD-PARTY-NOTICES.txt).
See [SECURITY.md](SECURITY.md) to report a vulnerability and [CONTRIBUTING.md](CONTRIBUTING.md) to contribute.
