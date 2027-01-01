# sPHENIX EMCal as the PVDIS forward-angle EC: layout study

Status: draft for discussion (2026-12-20). Three candidates, all of whole sectors in the real sector box (decision 13), readout downstream by default: **P1** and **P2** (2026-12-18) and **P3** (2026-12-20). The interactive 3D view is a separate page: [3D/layout_pvdis_3d.html](3D/layout_pvdis_3d.html). The SIDIS study was outdated and is removed. Log: [log.md](log.md).

**Contents**

1. [Comparison](#1-comparison)
2. [Setup](#2-setup)
3. [The unit: a sector and its pieces](#3-the-unit-a-sector-and-its-pieces)
4. [S1 (record): slide pattern with no cuts, corners filled by whole sectors turned 90°](#4-s1-record-slide-pattern-with-no-cuts-corners-filled-by-whole-sectors-turned-90)
5. [P1: pinwheel of whole sectors, round hole](#5-p1-pinwheel-of-whole-sectors-round-hole)
6. [P2: pinwheel with a square hole (easier support)](#6-p2-pinwheel-with-a-square-hole-easier-support)
7. [P3: two quarter-barrel arcs per arm, square hole](#7-p3-two-quarter-barrel-arcs-per-arm-square-hole)
8. [Outer limit: the hall floor, not the magnet endcap iron](#8-outer-limit-the-hall-floor-not-the-magnet-endcap-iron)
9. [Open questions (numbered for answers)](#9-open-questions-numbered-for-answers)

## 1. Comparison

Terms:

- A **sector** is one mechanical sPHENIX unit in its own box (TDR wording): 24 η rows × 4 φ blocks = 96 blocks. There are 64 in stock, 32 of each mirror-image "side" (z > 0 and z < 0 in sPHENIX).
- **Pieces 1–6** are a sector's 4-row groups, counted from the η = 0 end. Block tilt grows from 0° (piece 1) to 46° (piece 6).
- A **sector pair** is two sectors joined end to end at η = 0, as installed in sPHENIX (the sPHENIX Geant4 code calls this a "sector").
- A run label lists its pieces: `123456` is one whole sector, and `654321|123456` is a whole sector pair.
- **Readout side** (`--readout`; decision 7):
  - `back`: light guides and SiPMs downstream. **Default since 2026-12-18.** It is the `front` layout turned around as a whole: same bars, piece 1 still at the hole.
  - `front`: SiPM end facing the target, the native sPHENIX orientation (earlier called orientation A).

**The candidates** (updated 2026-12-21: all 64 sectors in each, smaller square holes, STAR modules in the P2 and P3 hole corners). Every bar is one whole sector in its own box, **no sector is cut**; the boxes are drawn as outlines, coloured by sPHENIX half (blue z > 0, orange z < 0, the mirror image; the same colours as the GEMC geometry and the 3D view; `simulation.md` section 2), and the overlap check runs box to box with 5 mm between boxes.

- **P1**, a pinwheel: four identical arms of flat-stacked bars that run outward from a round hole (R 100 cm). **All 64 sectors** (16 bars per arm). Section 5.
- **P2**, the same pinwheel with a **square hole of 210 × 210 cm**, for simpler support, its arms slid 15.6 cm along their length so that each arm meets the next one (2026-12-22), and **48 STAR FECal modules** (the spares of the large-angle EC, 12 per corner) in the hole corners. All 64 sectors. Section 6.
- **P3** (you, 2026-12-20), a pinwheel with a square hole (208 × 208 cm) whose arms are **two arcs of 8 sectors each, exactly as sPHENIX fans them** (11.25° apart): the minimum change to the sPHENIX EMCal; 48 STAR modules in the hole corners. All 64 sectors. Section 7.
- The earlier versions (56 sectors in P1 and P2, square holes 230 and 210 cm, no STAR modules) are described in `log.md`; their numbers below are marked "before".

**Readout back (default):**

| Layout | Sectors / STAR modules | Empty (whole / R 110–240) | < 10 X0 | Incidence median / max | z of blocks + LG / boxes / STAR (cm) | Max physical R, blocks / boxes (cm) | Lowest point (floor −300) |
|---|---|---|---|---|---|---|---|
| **P1** | 64 / 0 | **8.8% / 5.8%** (before: 8.5 / 5.1) | 21.4% | 57° / 90° | 335.5–352.6 / 332.2–357.8 / – | 371 / 389 | −289.8 cm |
| **P2** | 64 / 48 | **6.2% / 4.2%** (before: 15.8 / 13.0) | 18.0% | 58° / 90° | 335.5–352.6 / 332.2–357.8 / 332.2–385.0 | 371 / 389 | −282.1 cm |
| **P3** | 64 / 48 | **12.6% / 8.5%** (before: 17.8 / 13.1) | 19.1% | 62° / 90° | 336.1–390.3 / 332.2–395.5 / 332.2–385.0 | 334 / 355 | −293.4 cm |

**Readout front** (the readout-back layout turned 180° about the vertical axis through the middle of its box z range, as GEMC turns its mother: no re-packing; the STAR modules mirrored in X with it but kept at the same z, readout downstream):

| Layout | Sectors / STAR modules | Empty (whole / R 110–240) | < 10 X0 | Incidence median / max | z of blocks + LG / boxes (cm) |
|---|---|---|---|---|---|
| P1 | 64 / 0 | 13.0% / 9.4% | 22.5% | 15° / 35° | 337.3–354.4 / 332.2–357.8 |
| P2 | 64 / 48 | 7.9% / 5.7% | 19.2% | 17° / 35° | 337.3–354.4 / 332.2–357.8 |
| P3 | 64 / 48 | 10.9% / 5.9% | 17.2% | 22° / 63° | 337.4–391.6 / 332.2–395.5 |

Columns:

- **Empty**: fraction of straight tracks from the target, spread uniformly over the R 100–250 annulus, that cross no absorber (sPHENIX blocks or STAR stacks). **R 110–240**: the same, with 10 cm edges excluded.
- **< 10 X0**: tracks with less than 10 X0 of absorber, including the empty ones. A STAR stack counts with its own X0 (37.7 cm = 18.1 X0).
- **Incidence**: track-to-fiber angle per sPHENIX block, including blocks beyond R = 250.
- **z**: the old EC spans 332.2–382.7 cm. **Max physical R**: largest radius of any block or light-guide corner, and of any box corner. **Lowest point**: the lowest box or module corner; the limit is the hall floor, 300 cm below the beam (user, 2026-12-21; section 8).

What the tables say:

- **Coverage.** P2 now covers best inside R 100–250 (6.2% empty against P1's 8.8%): the smaller square hole, the STAR modules in the hole corners and, above all, its arms slid to close the arm junctions (2026-12-22: −4.7 points). P3 gains 5 points from its smaller hole and the STAR modules. > 10 X0 at R = 105 / 110 / 115 / 120 cm: P2 19 / 53 / 69 / 74%, P3 22 / 33 / 63 / 68%.
- **Outer edge.** The 8 sectors added to P1 cover mainly beyond R = 250: > 10 X0 at R = 250 / 260 cm rises from 49 / 39% to 58 / 53%. In P2 the smaller square pulls every arm 10 cm inward, and the sectors keep their length, so the outer edge moves in too: 80 / 56% before, 70 / 55% now, even with the 8 added sectors (65 / 49% before the arms were slid). P3: 55 / 27%.
- **Readout front** is now what GEMC runs: the back layout turned, not re-packed. It covers less than back in P1 (13.0% against 8.8%) and in P2 (7.9% against 6.2%); for P3 it covers better (10.9%), as before.
- **Track angle.** Readout back: median 57–62°, up to 90° in piece 6, where tracks cross the fibers almost at right angles. Readout front (turned): 15–22°, wider than the re-packed front (12–19°). How well blocks measure a shower at these angles is what the GEMC tests show (study `ec_fa_sphenix`).
- **Depth.** P1 and P2 are one box deep (25.6 cm), with about 25 cm of the old EC's z range free behind them. P3's arcs curve, and in each arm one arc sits about 9.5 cm behind the other: 63 cm deep (box backs 13 cm past the old EC back face). The STAR modules are 52.8 cm long with their readout space (to z = 385.0 cm, 2.3 cm past the old EC back face).
- **Sectors.** All three use all 64 sectors (32 + 32): no sPHENIX spares are left. P2 and P3 each use all 48 spare STAR modules.
- **STAR modules** are another calorimeter at the hole edge: non-projective (parallel to the beam, 17° tracks at R = 100 cross module edges), 18.1 X0 in 37.7 cm, read out by their own SiPMs. They need a holder in each corner, 5 mm from the sector boxes. Clusters near the hole will cross two detector types.

The three layouts, readout back, seen from the target (green: STAR modules):

![P1, P2 and P3, readout back, seen from the target](layout/pvdis/figs/patterns_P1_P2_P3_readoutback.png)

The same three from other directions (fill: pieces 1–6, block tilt 0° → 46°; outlines: sector boxes, blue z > 0 / orange z < 0 half; green: STAR modules):

- **3D**, from the target side and from downstream, showing the block faces on that side. The beam direction is stretched ×4 so the depth shows.

![3D views](layout/pvdis/figs/views3d_P1_P2_P3_readoutback.png)

- **Interactive 3D**, true scale, readout back, P1/P2/P3: [3D/layout_pvdis_3d.html](3D/layout_pvdis_3d.html) (open it in a browser; it works the same as a local file or from a web server).
- **Back view**, true size (not projected from the target), seen from downstream, so +X is on the left. Black: the hall floor, 300 cm below the beam. The box ends, not the blocks, reach furthest out.

![back view](layout/pvdis/figs/back_P1_P2_P3_readoutback.png)

- **Side (YZ) and top (XZ) views** of the whole layout, all sectors overlaid, z stretched. P1 and P2 sit in z = 332–358 cm; P3's arcs fill the old EC's depth and pass its back face; the STAR modules reach z = 385 cm.

![side and top views](layout/pvdis/figs/sidetop_P1_P2_P3_readoutback.png)

The three layouts with the readout front (the back layouts turned), seen from the target:

![P1, P2 and P3, readout front, seen from the target](layout/pvdis/figs/patterns_P1_P2_P3_readoutfront.png)

**Readout side.** Only `back` is built; `front` is the `back` layout turned 180° about the vertical axis (in GEMC, in the gcard). The earlier re-packed `front` layouts (each built for its own orientation) were removed on 2026-12-21; their findings, for the record:
- for P1 and P2 the turn itself made `back` cover better, through the 9° azimuthal tilt that then leans against the tracks (the cracks between bars no longer line up with them); for P3 `back` covered worse, because the turned arcs are convex toward the target;
- the price of `back` is the incidence (56–62° against 12–19°).

**What the box costs** (P1, P2 and S1, readout front, before the z-anchor fix). Empty fraction for the same layout recipes, run without a box, with the simulation's box, and with the real box:

| Layout | No box (before) | Simulation box (149.4 cm long, 22.4 cm outer width) | Real box (171.5 cm, 22.8 cm) |
|---|---|---|---|
| S1 | 6.0% (64 sectors) | 8.3% (60) | 15.0% (56) |
| P1 | 8.6% (60) | 13.6% (56) | 15.2% (56) |
| P2 | 9.9% (60) | 16.2% (56) | 18.5% (56) |

- **Width.** Flat-stacked bars sit at the box's widest face, not at the blocks: the pitch grows from 21.8 cm (block back face 21.3 + gap) to 23.3 cm (box outer face 22.8 + gap). About 9% of each bar's width (2.0 of 23.3 cm) is box and gap, not absorber; before it was 2%. In P3's arcs the wedge-shaped boxes touch as in sPHENIX, so this loss is gone inside an arc.
- **Length.** The real box runs 21 cm past the blocks at the piece-6 end. In P1, P2 and P3 that end points outward, beyond R = 250 (in S1 it cost the corners most: section 4).
- **One bar per arm lost** (earlier recipe). In P1 and P2 the arm held 14 bars, not 15 (the 15th would have had less than 30 cm inside R = 250). Since 2026-12-21 each arm holds 16 bars, all 64 sectors, regardless of that rule.
- The box shape is still uncertain (tilt, rails, exact length: section 3). The simulation-box column brackets how much a better-known box could recover.

Depth: piece 6 has 23–43% of its tracks below 15 X0 (readout back: P1 43%, P2 29%, P3 23%; readout front: 41%, 38%, 29%). This is the open question carried over from SIDIS.

How each layout is built: sections 5 (P1), 6 (P2) and 7 (P3); S1 (record): section 4. Setup and conventions: section 2. The unit, the sector pair and the sector box: section 3.

Records kept (readout front, earlier names `_A_`):

- the box layouts before the z-anchor fix: `layout/pvdis/*_A_*_box{real,sim}_*`, `figs/*_S1_P1_P2_boxreal.png`;
- the layouts without a box: `*_A_tol30_pieces.csv`, `*_A_pw_pieces.csv`, `figs/patterns_S1_P1_P2.png`.

## 2. Setup

|  | SIDIS (record) | PVDIS (this study) |
|---|---|---|
| target centre z | -350 cm | 10 cm |
| old FA EC front (front of its Pb shield) | 439.18 cm | 332.18 cm |
| annulus R (projected to the front) | 95–220 cm | **100–250 cm, rough outer edge** (old EC 100–265) |
| old shower back face | 489.70 cm | 382.70 cm |
| track angle at the EC | 7–16° | 17–38° |

Conventions:

- **Readout downstream** (`--readout back`, the default): light guides, SiPM boards and cables are behind the blocks.
- **z anchor** (decision 2): the upstream-most point of the layout, the box front, sits at the old EC front, z = 332.18 cm.
  - With the readout downstream the box front is its rail side (sPHENIX R 115.6 cm). Blocks and light guides span z = 335.5–352.6 cm, boxes 332.2–357.8 cm, inside the old EC's 332–383 cm.
  - The 7.5 cm readout space (TDR: light guide + SiPM boards + cables) now lies behind the blocks. Its last 4.96 cm, beyond the LG tips, ends at z = 357.6 cm, just inside the box (sPHENIX R 90 against the LG tips at about R 95.3).
  - Readout up only: the readout space starts at the old EC front (decision 10), and so does the box front, 5.3 cm in front of the nearest LG tip.
- 5 mm clearance between sector boxes (decision 11).

Numbers, piece tables and STAR module tables: `layout/pvdis/*_readoutback_pw_boxreal_*` (and `_readoutfront_`, the back layouts turned), made with `layout_study.py ... --setup PVDIS --box real [--readout front] [--p3h 104]`. Figures: `layout_figs.py PVDIS`. Commands: `readme.md`.

## 3. The unit: a sector and its pieces

![unit](module/figs/unit_sector.png)

- One sPHENIX sector is 24 blocks long (about 150 cm) and 4 blocks wide.
- The slides cut it every 4 blocks into **pieces 1–6**. Blocks stay glued to their sawtooth support and light guides (LG); nothing else is cut. The PVDIS layouts here use whole sectors only.
- The block tilt grows along the sector, 0° at piece 1 to 46° at piece 6, because the sPHENIX blocks point at a vertex about 1 m away.
- The SoLID target is 3.3 m (PVDIS) to 8 m (SIDIS) away, so the native tilt matches SoLID tracks only roughly.
- The grey LG / SiPM end faces the sPHENIX IP. In SoLID it is downstream by default (readout `back`); facing the target (`front`) is the native orientation.
- In SoLID the sector's long direction becomes a bar (X) and the sPHENIX radius becomes the beam direction (z).

**The sector pair and the sector box.**

![sector pair](module/figs/unit_sector_pair.png)

- In sPHENIX two sectors sit end to end at η = 0 (z = 0): a sector pair, `654321|123456`. The z < 0 sector is the mirror image.
- Each sector has its own thin stainless box, and we reuse it as it is (decision 13). The layouts below place it with every sector.
- The box in the sPHENIX simulation (black) is a tight shell: 149.4 cm long, R 93.5–113.3 cm, tilted 9° with the blocks.
- The real box (red) is **171.5 cm long** (slide 6); by eye the extra 20 cm is all at the high-η end (piece 6). Its depth is drawn as the TDR envelope R 90–115.6 cm, which includes a 3.7 cm rail layer that may be outside the box. It holds the electronics, cooling and sawtooth.
- End view: the blocks do not fit an untilted 11.25° wedge (grey dotted), so the real box must be tilted like the blocks, as in the simulation, unless the TDR drawing predates the tilt. To be checked with sPHENIX drawings.
- **Box used in the layouts ("real"):** the simulation box's tilted side walls extended to the TDR depth R 90–115.6 cm, 171.5 cm long, flush with the blocks at η = 0. Cross-section 17.7 cm wide at the front, 22.8 cm at the back (red in the end view). The back width comes from the TDR depth, which includes the 3.7 cm rail layer; without it the box would be about 22.1 cm wide.
- Details and the slide: `module_spec.md`, "Sector box".

**Check of my rebuild.** I rebuilt a sector pair from the sPHENIX production geometry file and C++ code and checked it against sPHENIX itself:

- no overlaps between blocks;
- 0.38 mm gaps between neighbours (= 2 × their assembly spacing);
- every block and LG sits inside the simulation's sector box: at least 0.278 cm inside its outline (expected 0.273 = 0.159 cm tolerance + 0.076 cm wall + 2 × 0.019 cm spacing), so 0.04 cm clear of the wall's inner face;
- median depth 19.7 X0 seen from their IP (TDR: 20.1 X0). See `module/validate_native_sector_pair.md`.

The piece lengths also reproduce the slide's numbers: 46/52/56/118/150 cm on the slide vs 44/51/56/119/149 cm here.

## 4. S1 (record): slide pattern with no cuts, corners filled by whole sectors turned 90°

Record only, not redone for the readout downstream. It was built with the readout front (earlier orientation A). Its box front sits 0.2 cm upstream of the old EC front, because the z-anchor fix went into the pinwheel code only.

![S1 PVDIS](layout/pvdis/figs/S1_A_tol30_boxreal_front.png)

How it is built:

- Bars as on slide p9, every one a whole sector run in its box:
  - hole rows: `123456` from the hole edge on each side;
  - above and below the hole: sector pairs `654321|123456`, including the outermost rows, which overhang the circle.
- The sector-pair bars' blocks span about ±145 cm, but their boxes ±171.5 cm, so the four 45° corners stay open.
- So each corner gets whole sectors turned 90° about the beam (vertical columns), piece 1 next to the hole rows.
  - Each column is set down onto the hole rows' boxes.
  - Columns are stacked outward in X from the ends of the sector-pair boxes (projected X ≈ 183, 206, 230 cm).
  - Each column's sector side is chosen so its 9° azimuthal tilt leans with the track.
- The bars take 44 sectors. Each corner could take 5 more, but a 4th column would start beyond R = 250, so 3 per corner are placed and 8 sectors stay unused.

Result:

- 0 cuts; 56 sectors (28 / 28 per side); **15.0% empty**, 11.2% away from the edges;
- incidence median 19.6°, max 37°;
- 900 blocks have their projected centre beyond R = 250 (square-ish outer edge).
- In the code this is `S1 --tol 30 --setup PVDIS --box real --readout front` (S1 flags `nv`).

## 5. P1: pinwheel of whole sectors, round hole

![P1, readout back: seen from the target, and the absorber depth](layout/pvdis/figs/P1_readoutback_pw_boxreal_front.png)

Why it works: on PVDIS one whole sector is about 145 cm long as seen from the target. The annulus is 150 cm wide, so every bar can be one whole sector pointing outward. Its box's extra 21 cm lies beyond R = 250.

How it is built:

- One arm (the right one) is a stack of 16 horizontal bars, 23.3 cm apart, so the four arms use all 64 sectors (2026-12-21; before: 14 bars, 56 sectors, 8 spares). Each bar is one whole run `123456`, piece 1 inward.
- The other three arms are this arm turned by 90°, 180° and 270° about the beam. Each arm covers one side of the hole plus one corner.
- The 5 bars below Y = 0 start on the hole circle.
- The 11 bars above Y = 0 start at the seam with the next arm (projected X ≈ 112 cm), where their boxes clear the next arm's boxes by 5 mm. The one nearest Y = 0 sits on the hole circle (X ≈ 100 cm). The outermost one would fit 22 cm closer to the hole; it is kept aligned with the others (you, 2026-12-21), which costs a few points of coverage at R 250–260 cm.
- Every box is checked against every other box: minimum clearance 0.500 cm.
- Stock: the 11 bars above Y = 0 would need 44 sectors of one side over the four arms, more than the 32 available. So in each arm the 3 bars nearest Y = 0 above it use the other side, with the other azimuthal tilt: 8 bars per arm of each side (the 8 sectors added on 2026-12-21 sit next to the bars of that side, and the others moved two bars outward).

![P1 top view](layout/pvdis/figs/P1_readoutback_pw_boxreal_top.png)

- Top view of the bar nearest Y = −54 cm: its box starts flush with piece 1 and runs 21 cm past piece 6. The light guides (grey) are downstream.
- Block tilt runs 0° → 46° from the hole outward, leaning inward, while the tracks run outward at 17° → 38°. So the angles add up along the bar: median incidence 29° in piece 1 and 81° in piece 6.

![P1 side view](layout/pvdis/figs/P1_readoutback_pw_boxreal_side.png)

- Side view (YZ) of the blocks at X = 25–31 cm: each flat bar is a wedge of 4 fanned φ blocks.

Result:

- readout back: 0 cuts; 64 sectors (32 / 32 per side); **8.8% empty**, 5.8% away from the edges; incidence 57° median. At R = 250 / 260 cm, > 10 X0 for 58 / 53% of φ (before: 49 / 39%).
- readout front (back turned): 13.0% empty, 9.4% away from the edges; incidence 15° median.

## 6. P2: pinwheel with a square hole (easier support)

![P2, readout back: seen from the target, and the absorber depth](layout/pvdis/figs/P2_readoutback_pw_boxreal_front.png)

How it is built:

- Same as P1, but every bar starts on one line: projected |X| or |Y| = 105.0 cm, so the hole is a 210 × 210 cm square (corners at R 148 cm). 4 bars per arm lie below Y = 0 (their outer edge, 93 cm, stays inside the square) and 12 above: 16 per arm, all 64 sectors (2026-12-21; before: 5 + 9 bars, a 230 × 230 cm square set by the 5 hole-side bars, 56 sectors).
- The boxes clear each other with no extra shift.
- **Arms slid along their length** (you, 2026-12-22, `slide`): the bars are stacked from Y = 0, so the 4 bars below Y = 0 ended at Y = −94.6 cm (box) while the next arm starts at −102.5 cm. That left a strip about 19 cm wide (seen from the target, < 10 X0) at each of the four arm junctions, from the hole out past R = 250: 4.3% of R 100–250 empty, 40% of P2's empty area. Each arm now slides 15.6 cm along −Y (toward the next arm) until its boxes are 0.5 cm from the next arm's; the boxes lean, so they overlap 7 cm in projection while 0.5 cm apart in 3D. All four arms are turned copies, so all four junctions close; the square hole is unchanged, and the open end moves to the arm's outer end (R > 280 cm).
- The thin slots between neighbouring bars (3–4 cm with no absorber, seen in the depth map) stay: a sector is a wedge of the barrel (21 cm wide at its front, 19 cm at its back), so two flat neighbours touch along one edge only; the box walls and the 5 mm gap add to it. P1 has the same slots; P3's arcs keep the sPHENIX fan and avoid them.
- Stock: 4 bars per arm above Y = 0 take the other side, with the other azimuthal tilt (8 of each side per arm).
- **STAR FECal modules** fill the four hole corners (you, 2026-12-21): the 48 spare modules of the large-angle EC (`../ec_LA_STAR_FECal`: 374 in stock, 326 in its layout L2), 12 per corner. A module is 2 × 2 towers, 11.114 cm square at a 11.144 cm pitch, a 37.7 cm stack (18.1 X0) between two 0.6 cm plates and 13.9 cm of readout space behind; parallel to the beam, its front at the EC front plane (z 332.2–385.0 cm).
  - Placement (`star_corners`): a grid whose outer faces start at the hole edge, moved inward until module and readout space clear the sector boxes by 5 mm; in each corner a block at the corner tip, symmetric about the corner's diagonal (you, 2026-12-22): two modules wide along both hole edges, four deep (2 × 4 + 2 × 4 − 2 × 2 = 12), every module reaching R ≥ 100 cm seen from the target. The four corners are the same, turned by 90°. (The 2026-12-21 version took the 12 with the most area beyond R = 100 cm; 21 cells tied, all fully beyond it, and the tie fell to loop order: one edge 6 deep, the other 3.) Module table: `layout/pvdis/P2_readoutback_pw_boxreal_star.csv`.
  - Filling each corner completely to R = 100 cm would take about 25 modules per corner (100 in all); the 48 cover the corner tips and leave strips along the square's sides.

![P2 top view](layout/pvdis/figs/P2_readoutback_pw_boxreal_top.png)

- Top view of the bar nearest Y = −54 cm, as for P1.

![P2 side view](layout/pvdis/figs/P2_readoutback_pw_boxreal_side.png)

- Side view (YZ) of the blocks at X = 25–31 cm, as for P1.

Result:

- readout back: 0 cuts; 64 sectors (32 / 32 per side); 6144 blocks; 48 STAR modules; **6.2% empty**, 4.2% away from the edges (10.9%, 9.1% before the arms were slid; 15.8%, 13.0% before 2026-12-21); 18.0% below 10 X0; incidence 58° median. > 10 X0 at R = 105 / 110 / 115 / 120 cm: 19 / 53 / 69 / 74% of φ.
- readout front (back turned; STAR modules mirrored in X, same z): 7.9% empty, 5.7% away from the edges; incidence 17° median.
- The outer edge is square-ish (overhangs R = 250 at the 45° corners). It moved 10 cm inward with the hole: > 10 X0 at R = 250 / 260 cm for 70 / 55% of φ (before 80 / 56%; 65 / 49% before the arms were slid).

## 7. P3: two quarter-barrel arcs per arm, square hole

![P3, readout back: seen from the target, and the absorber depth](layout/pvdis/figs/P3_readoutback_pw_boxreal_front.png)

Why: in sPHENIX the wedge-shaped sector boxes are made to sit side by side around the barrel. Keeping groups of sectors as sPHENIX built them is the minimum change to the EMCal, and the boxes then tile with no wasted gap.

How it is built (`layout_study.py ... P3`, `build_quarter_pinwheel`):

- An **arc** is 8 whole sectors of one sPHENIX half at the native 11.25° spacing, unchanged: a quarter of that half of the barrel. The real boxes touch, as in sPHENIX.
- In the right arm the barrel axis runs along X and each bar is one sector with piece 1 at the hole, as in P2. The arc curves in YZ:
  - readout front: concave toward the target, readout facing it (the native sPHENIX side: read out at the barrel's inner radius);
  - readout back (default): the same arc turned around, convex toward the target, readout downstream.
- **Each arm is two arcs side by side**, one of each sPHENIX half (one of them turned 180° about the beam so its piece 1 is inward too): 16 sectors per arm, 32 / 32 per side, all 64.
- Placement (you, 2026-12-20: two arcs "in perfect parallel side by side", one "a few cm downstream", moved "closer to the other to cover the gap"; no tilt, no overlap). Each arc is a rigid body:
  - both arcs untilted and parallel: their mean direction along the beam, no turn about the barrel axis;
  - the upper arc sits downstream of the lower one and slides toward it until, seen from the target, the two block edges meet: no gap and no overlap along the seam (out to R = 240; the edges are not perfectly straight, so up to 3 cm overlap in places);
  - the downstream offset is the smallest that keeps the boxes 5 mm apart: 9.5 cm;
  - the four arms form the P2 pinwheel around a **square hole of half-side 104 cm** (208 × 208 cm, corners at R 147 cm). You asked (2026-12-21) to shrink the earlier 105 cm by up to 10 cm, a bit less if needed to avoid overlap. Below 104 cm the upper arc can clear the next arm only by moving much further downstream (offset 14 cm at h = 103, 26 cm at 100, 48 cm at 95, against 9.5 cm), so 104 cm is the smallest half-side that keeps the arms as they are. Arms move only outward, as in P2: they were already 5 mm apart.
  - 48 STAR FECal modules in the hole corners, 12 per corner, placed as in P2 (section 6); module table `layout/pvdis/P3_readoutback_pw_boxreal_star.csv`.

![P3 top view](layout/pvdis/figs/P3_readoutback_pw_boxreal_top.png)

- Top view of the bar nearest Y = −54 cm, as for P1: here one sector of an arc.

![P3 side view](layout/pvdis/figs/P3_readoutback_pw_boxreal_side.png)

- Side view (YZ) of the blocks at X = 25–31 cm: the arcs of the upper and lower arms, convex toward the target (readout back). The upper arm's arc there is its downstream one.

Result:

- readout back: 0 cuts; 64 sectors (32 / 32 per side); 6144 blocks; 48 STAR modules; **12.6% empty**, 8.5% away from the edges; 19.1% below 10 X0 (before: 17.8%, 13.1%, 22.6%). Incidence 62° median, 10–90% 33–84°, max 90°. z 332–396 cm.
- readout front (back turned; the earlier P3 front was re-packed): **10.9% empty**, 5.9% away from the edges; 17.2% below 10 X0. Incidence 22° median, 10–90% 8–44°, max 63°. z 332–396 cm.
- Where the empty area is:
  - the square hole's corners, now partly filled by the STAR modules (the strips along the square's sides stay open);
  - the outer corners; with the readout back the arms look shorter from the target and leave large open corners (> 10 X0 at R = 260 cm for 27% of φ);
  - not the seam between an arm's two arcs, which is now closed (before 2026-12-20 the arcs had box contact at the same z: with the readout back they overlapped by 17–20 cm seen from the target, with the readout front they left a 5–8 cm gap).
- **Depth:** the curvature and the 9.5 cm offset use the whole old-EC depth and more. The box backs pass the old EC back face (382.7 cm) by about 13 cm with either readout.
- Max physical radius: blocks 334 cm and boxes 355 cm (section 8: the limit is the hall floor; lowest point y = −293.4 cm).

Numbers and piece tables: `layout/pvdis/summary_readout{back,front}_pw_boxreal_gap0.5_P3.md`, `P3_readout{back,front}_pw_boxreal_pieces.csv`.

## 8. Outer limit: the hall floor, not the magnet endcap iron

- **2026-12-21 (user):** "we may not have endcap iron any more, the true limit is the hall floor which is 3m below the beamline". So the outer limit is y > −300 cm, not R < 270 cm.
- P1 and P2 meet it: box corners reach y = −289.8 cm (P1) and −292.4 cm (P2); the GEMC mother (`simulation.md`) −290.0 / −292.5 cm.
- The corners still overhang R = 270 cm: blocks reach a physical R of 334–342 cm and boxes 355–362 cm (P1, P2, P3). That matters only if the endcap iron (`magnet_moved` v4: inner R 270 cm, z 209–530 cm) stays; the stock full-SoLID gcards still contain it.
- Earlier test with that limit, kept for reference: P1 without boxes and `--rphys 268` needed 28 cuts and left 13.3% empty.

## 9. Open questions (numbered for answers)

1. ~~S1 or P2?~~ *(2026-12-18: P1 and P2 go on to further tests, readout downstream by default.)*
2. The box drives the loss (6–9 points with the readout front). The real sector drawing (length, tilt, rails, wall thickness) would settle it. *(2026-12-18: you will try to get it later.)*
3. Clearance between boxes is 5 mm (decision 11). Boxes could sit closer; each mm is worth about 0.4 points of coverage. *(Noted, 2026-12-18: kept at 5 mm for now.)*
4. ~~8 of the 64 sectors are unused in P1 and P2. Use them, or keep them as spares?~~ *(2026-12-21: used; all three layouts use all 64.)*
5. ~~P2's square hole is now 230 × 230 cm. Acceptable?~~ *(2026-12-21: 210 × 210 cm, with STAR modules in the corners.)*
6. In P1/P2, 3 (P1) or 4 (P2) bars per arm take the other sector side, with the other azimuthal tilt (stock of 32 per side). Acceptable?
7. ~~The iron at R = 270 cm (section 8): when should it come back in, and with how much clearance?~~ *(2026-12-21: no endcap iron expected; the limit is the hall floor, 300 cm below the beamline.)*
8. With the readout downstream, tracks meet the fibers at 57–62° (median), up to 90° in piece 6. The GEMC test has to show whether that is acceptable. If it is not, the alternative is the readout front (15–22° as the turned back layout).
9. In P1 (readout back) the hole-side block corners project to R 97.9 cm, 2 cm inside the R 100 hole (readout front: 100.1). Acceptable, or pull those bars out?
10. P3: the box backs reach z = 396 cm with either readout, 13 cm past the old EC back face. Acceptable?
11. ~~GEMC: rebuild P1back and P2back from the new tables, add P3back, and model the STAR modules in the corners (with their own hit process, or as a second detector)?~~ *(2026-12-22: done, `simulation.md`: P1back, P2back, P3back from these tables; the STAR modules as the second detector `solid_sphenix_emcal_star` with the LAEC's hit process `solid_star_fecal`. Open: the STAR modules' 1.5 cm fiber-loop space in front of the EC front plane.)*
12. STAR modules in the hole corners of P2/P3: a holder 5 mm from the sector boxes in each corner, and a second calorimeter type next to the hole (non-projective, own readout). Acceptable? Only the 48 spares are used: the corners are filled at their tips, not along the square's sides (about 100 modules would fill them to R = 100 cm).

Deferred (2026-12-18): re-tuning the layout recipes for the box (hole-side bars). The 8 spare sectors: used since 2026-12-21.
