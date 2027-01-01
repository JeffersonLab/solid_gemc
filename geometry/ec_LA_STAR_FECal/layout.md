# STAR FCS ECal as the SIDIS large-angle EC: layout study

Status: Gate 1 passed (2026-12-18): L2 baseline, R 70, loop end from the PHENIX drawing (section 8).

Changes of 2026-12-18 (user):
- the inner boundary is lowered from R 83 to **R 70 cm** (guidance, not a hard limit), and the acceptance moves inward
  with it;
- **fiber-loop end upstream only**;
- the old "L2c" is now **L2**; the inner-pushed row variant was dropped.

## 1. Comparison

Terms:
- A **tower** is one readout channel, 5.542 × 5.542 cm.
- A **module** is the mechanical unit: 2 × 2 optically isolated towers, 11.114 cm square, pitch 11.144 cm, never split.
  There are 374 in stock (1496 towers), from the two STAR walls.
- A **row** is a horizontal line of modules at one y; a **run** is a contiguous stretch of modules in a row.
- The **loop end** is the module end where the WLS fibers turn back. It faces the target here. The other end carries
  the light guides, SiPMs and FEE (the **readout end**).
- **d** is the dead depth in front of the Pb/scint stack: loop end + 0.1 cm steel + 0.5 cm plastic plate.

Two layouts fill the annulus between the inner guidance R 70 cm and the outer corner limit R 141 cm (cryostat wall at
144). Every module is parallel to the beam, as in STAR and in the old LAEC. Only the transverse arrangement of the
module faces differs:
- **L2**, rows. Horizontal rows, one centred on y = 0, mirror-symmetric. Each row's runs are centred in the free gap of
  that row, so rows slide sideways against each other (brick-like).
  - **326 modules**;
  - **5.1 % empty**, 31.4 % below 16 X0 (loop end as in the PHENIX drawing).
- **L1**, one grid. All rows and columns aligned, like the STAR walls; only the grid offset is optimized.
  - **308 modules**;
  - **7.7 % empty**, 36.0 % below 16 X0.

Both leave modules over: 48 (L2) or 66 (L1) of the 374.

![L1 and L2 seen from the target](layout/figs/patterns_L1_L2.png)

| SIDIS LAEC layout | Modules (towers) | Loop end | Empty (whole / R 80–127) | < 10 X0 | < 16 X0 | Contained 1 R_M | Track angle min / median / max |
|---|---|---|---|---|---|---|---|
| **L2 rows** | **326 (1304)** | ≈ 1.5 cm, PHENIX drawing | **5.1 % / 0.0 %** | 21.0 % | **31.4 %** | 66.3 % | 13.7° / 20.7° / 25.5° |
| L2 rows | 326 | 18.37 cm, STAR box | 18.4 % / 2.7 % | 32.0 % | 39.7 % | 59.3 % | same |
| L1 grid | 308 (1232) | ≈ 1.5 cm | 7.7 % / 0.0 % | 25.2 % | 36.0 % | 61.4 % | same |
| L1 grid | 308 | 18.37 cm | 20.7 % / 4.7 % | 34.4 % | 43.0 % | 54.8 % | same |
| ideal solid annulus 70–141 | — | ≈ 1.5 cm | 0.0 % / 0.0 % | 11.0 % | 19.8 % | 83.1 % | same |
| ideal solid annulus 70–141 | — | 18.37 cm | 9.3 % / 0.0 % | 23.5 % | 31.3 % | 72.7 % | same |
| **old LAEC** (shower block as a solid annulus 83–137) | — | — | **5.4 % / 0.0 %** | 29.4 % | **43.2 %** | 59.9 % | same |

Columns:
- **Empty:** fraction of straight tracks from the He3 target centre, spread uniformly over R 70–137 at the front plane
  z = −62.8 cm, that cross no absorber. **R 80–127:** the same with 10 cm edges excluded.
- **< N X0:** Pb/scint depth along the track below N X0, including the empty tracks.
- **Contained 1 R_M:** the shower-max point (6 X0 into the stack) is at least 5.6 cm from any area without absorber.
- **Ideal annulus:** a solid absorber ring at the same z. No module layout can beat it.
- **Old LAEC:** the old shower block (z −57.7 to −12.3 cm, 18.0 X0) as a solid annulus, same tracks. Optimistic,
  because its hexagons are ignored.
- **J/ψ** (LH2 target at −315 cm, 15.5–28.5°): `layout/summary.md`. L2: 5.2 % empty, 33.6 % below 16 X0.

**What drives the loss.**
- **The outer edge, not the module size.** Straight tracks spread outward with depth. A track at 25.5° reaches R 137 at
  the front plane but leaves the outermost modules through their side before 16 X0.
  - So the inner edge is well covered at depth, even through its staircase (small notches at the steps remain).
  - The loss sits in a ring at the outer edge, capped by the cryostat.
  - The depth maps (section 4) show this.
- **The dead depth d widens that ring.** Each cm of non-absorber in front of the stack costs about 0.8 points of empty
  tracks (section 6).
- **The loop-end depth is therefore the biggest unknown.**
  - The PHENIX drawing suggests ≈ 1.5 cm of loops: d = 2.1 cm, 5.1 % empty. **This is the default** (user, 2026-12-18).
  - STAR's simulation reserves 18.37 cm, which includes their LED enclosure: d = 18.97 cm, 18.4 % empty.

**L2 against L1.** Sliding rows fit 18 more modules into the same envelope. That gives 2.6 points fewer empty tracks and
4.6 points fewer below 16 X0. L1 keeps STAR's simple aligned columns. L2 needs a support that lets each row sit at its
own x offset.

**Against the old LAEC.** With the short loop end, L2 is as good in empty tracks (5.1 vs 5.4 %) and better in depth
(31 vs 43 % below 16 X0).
- One reason: the old block has 5.1 cm of shield, preshower and support in front, so its shower starts deeper.
- The other: it stops at R 83, while the acceptance now starts at 70.

How each layout is built: sections 4 (L2) and 5 (L1). Setup: section 2. The unit: section 3.

## 2. Setup

| | SIDIS LAEC (this study) |
|---|---|
| target centre z | −350 cm (He3); J/ψ LH2 at −315 cm as a cross-check |
| upstream-most surface | old LAEC front (front of its shield): **z = −62.818 cm** |
| acceptance sample | straight tracks, uniform over **R 70–137** at z = −62.8 cm (13.7–25.5° from He3) |
| inner boundary | module inner edge R ≥ **70 cm** (guidance) |
| outer boundary | module outer corner R ≤ **141 cm**; cryostat inner wall at 144 |
| module axis | parallel to the beam (no tilt) |
| orientation | **loop end upstream**, readout end downstream |
| tower length | **54.3 cm** (loop end ≈ 1.5 cm, estimate) or **71.2 cm** (STAR box) |
| neighbours | LASPD z −65 (R 80–135) and GEM 4 z −68 (R 32–135) upstream; GEM 5 z +5 (R 42–99) downstream; LGC window z +97 |

Notes:
- **z range:** with the short loop end, the modules span z −62.8 to −8.5 cm (old LAEC −62.8 to −12.3).
- **GEM 5:** clear with the short loop end. With the STAR box the towers end at +8.4 cm, so GEM 5 would have to move
  ≥ 4.2 cm downstream (decision 9 allows it).
- **LASPD:** covers only R ≥ 80. Modules at R 70–80 have no LASPD in front.

Numbers: `layout/summary.md`, `layout/L1_modules.csv`, `layout/L2_modules.csv` (module centres and radii), made by
`python3 -I layout_study.py layout`. Figures: `python3 -I layout_figs.py layout/figs`.

## 3. The unit: a PHENIX PbSc module

![one module](layout/figs/unit_module.png)

**The module:**
- 2 × 2 towers, 4 readout channels, with a 2 mm leaky-fiber hole at the centre (PHENIX laser monitoring).
- The face is 11.114 cm square; modules stack at a 11.144 cm pitch (STAR: 5.542 cm towers + 0.03 cm clearance).
- PHENIX grouped 36 modules into a supermodule inside welded steel skins. STAR re-stacked single modules, with one FEE
  board per module.
- **Stack:** 66 scintillator tiles (4 mm, paper-wrapped) and 65 Pb plates (1.5 mm) = 37.73 cm = 18.0 X0. In the STAR
  simulation, 1 mm of steel and 5 mm of plastic close it at each end.

**The loop end** (upstream here):
- 36 WLS fibers per tower run the whole length and turn back in loops.
- PHENIX had the loops facing its beam. The drawing (NIM A499 Fig. 1, not to scale) shows them about 1.5 cm proud of the
  stack.
- STAR's simulation reserves 18.37 cm here, for the loops and an LED enclosure that lights them.

**The readout end** (downstream here):
- The PHENIX back box and PMT housings are about 7–8 cm (drawing).
- STAR adds an acrylic light guide, the SiPM board (4 × 3 × 3 mm² SiPMs per tower) and the FEE: "SiPM+FEE+cables" under
  5 cm.
- STAR reserves 13.9 cm, close to that sum, so it is used as is.

**Why the loop end faces the target** (user, 2026-12-18):
- it has the smaller real dead depth;
- no boards or cables sit in front of the shower;
- the SiPMs face away from the target.

STAR mounts it the other way round. The STAR LED monitoring then has to reach the loops from the front, or be replaced.

Sources and open points (the 33 cm on the talks, steel content, availability): `module_spec.md`.

## 4. L2: rows, mirror-symmetric, runs centred

![L2](layout/figs/L2_front.png)

How it is built:
- **Rows:** horizontal, at the module pitch (11.144 cm), one centred on y = 0, so the layout is mirror-symmetric up–down
  and left–right.
- **A row clear of the hole** (its edge nearer y = 0 at |y| ≥ 70) is one run:
  - as many whole modules as fit with every outer corner inside R 141;
  - centred on x = 0.
- **A row crossing the hole** has two runs, left and right:
  - each takes as many whole modules as fit between the R 70 circle (at the row edge nearer y = 0) and the R 141 corner
    limit;
  - each is centred in that gap.
- So rows slide sideways against each other. No module is cut or split; inside a run, modules sit at the native
  0.03 cm clearance.
- **Rows:** 25, holding 3–20 modules (numbers at the right of the figure). The 13 rows through the hole hold 12 or 14
  modules (6 or 7 per side).

Result:
- **326 modules** (1304 towers) of 374; 48 spare;
- inner edge R 70.1, outer corners R 140.9 cm;
- 146 modules lie (partly) inside R 99, in front of GEM 5.

![L2 depth along straight tracks, for the two loop-end depths](layout/figs/L2_depth_maps.png)

The depth maps show the outer edge as the only real loss. The ring of short tracks is narrow with the short loop end
(left) and wide with STAR's loop space (right). The inner staircase leaves small notches at the steps.

**Row offset.** Symmetric offsets were compared with the best asymmetric one from a scan:

| Row offset | Symmetric | Modules | Empty (loop ≈ 1.5 cm) | < 16 X0 | Contained | Empty (STAR box) |
|---|---|---|---|---|---|---|
| **0 (row on y = 0)** | **yes, baseline** | **326** | **5.1 %** | **31.4 %** | **66.3 %** | **18.4 %** |
| 5.57 cm (rows meet at y = 0) | yes | 322 | 5.0 % | 32.4 % | 65.3 % | 18.5 % |
| 8.60 cm (scan optimum) | no | 327 | 4.5 % | 31.4 % | 66.6 % | 18.0 % |

The symmetric layout gives up at most 0.6 points and keeps the mechanics simple.

## 5. L1: one aligned grid

How it is built:
- one square grid at the module pitch, all rows and columns aligned (the STAR wall pattern);
- every module with its inner edge at R ≥ 70 and its outer corners at R ≤ 141 is kept;
- the grid offset was scanned in 0.4 cm steps. Best: x0 = 0, y0 = 3.6 cm (so not symmetric up–down).

Result:
- **308 modules** (1232 towers);
- **7.7 % empty**, 36.0 % below 16 X0 with the short loop end.

An aligned grid cannot follow the circle at both edges row by row, so it holds 18 fewer modules than L2.

## 6. The loop-end depth decides the coverage

![dead-depth scan](layout/figs/dead_depth_scan.png)

The stack front was moved to z = −62.818 + d, for L2 and for the ideal annulus:

| d (cm) | Corresponds to | L2 empty | L2 < 16 X0 | L2 contained | Ideal empty | Ideal < 16 X0 |
|---|---|---|---|---|---|---|
| 0 | stack at the old front | 3.9 % | 30.5 % | 67.3 % | 0.0 % | 18.3 % |
| **2.1** | **loops ≈ 1.5 cm + plates (PHENIX drawing, default)** | **5.1 %** | **31.4 %** | **66.3 %** | 0.0 % | 19.8 % |
| 5 | | 7.1 % | 32.7 % | 65.0 % | 0.0 % | 21.8 % |
| 10 | | 11.3 % | 35.2 % | 62.9 % | 1.6 % | 25.4 % |
| 18.97 | STAR's loop space + plates | 18.4 % | 39.7 % | 59.3 % | 9.3 % | 31.3 % |

- **Rate:** about 0.8 points of empty tracks per cm of d. The gap to the ideal annulus (4–9 points) is the staircase at
  the outer edge.
- **What STAR's documents say about d** (`module_spec.md`, "STAR loop end"):
  - STAR's loop end is bare fiber loops. The Al cover and LED boards belong to each half's enclosure, not to the modules.
  - The 18.37 cm is just the remainder of the 71.21 cm (28.035 in) envelope.
  - The 2018 drawing puts the module's loop-end hardware about 3.4 cm beyond the stack (±1 cm).
  - So a bare module gives **d ≈ 2–4 cm, which is 5–7 % empty for L2**.
  - A dimensioned PHENIX module drawing (G. David et al., IEEE TNS 45 (1998) 692) would pin it down.
- **If the STAR LED box is kept in front**, the coverage falls to about 18 % empty. Then a thinner LED scheme, or
  none, is worth designing.

## 7. Known issues, deferred

1. **Straight tracks.** Electrons curve inward in the 1.4 T field, so the outer-edge loss here is an upper estimate.
   GEMC (Phase 3) gives the real figure.
2. **FA tracks.** At R 70 the LAEC now shadows forward-angle tracks:
   - the FA maximum (14.85°) reaches R 76 at the front plane and R 87 at the stack back;
   - the old LAEC (R ≥ 83) shadowed them at depth too.

   To check with GEMC tracks.
3. **Below the LASPD.** Modules at R 70–80 have no LASPD (R ≥ 80) in front for the trigger.
4. **Tilted (projective) modules** were argued out, not built: tilting toward the target pushes the module backs 10–16 cm
   outward, into the cryostat.
5. **Support, cables, cooling** are not modelled. The outer corners leave 3 cm to the cryostat.

## 8. Open questions (numbered for answers)

1. **Layout:** answered (user, 2026-12-18): **L2 is the baseline** for GEMC.
2. **Loop-end depth in GEMC:** answered (user, 2026-12-18): the PHENIX drawing (≈ 1.5 cm of loops, d = 2.1 cm) is the
   default for now. 2–4 cm (STAR documents) and 18.37 cm (STAR box) stay as variants. Still wanted: the PHENIX module
   drawing or the STAR FCS mechanical drawing.
3. **Inner edge:** answered (user, 2026-12-18): **R 70 kept**. The FA shadowing (item 7.2) is still checked in GEMC.
4. **Spare modules:** answered (user, 2026-12-18): the 48 left over are **for other use**.
5. **Availability:** HELIA slide 3 asks whether the STAR ECal is "reserved for EIC?". To be confirmed with STAR.
6. **Phase 3:** answered (user, 2026-12-18): yes, one module first, then copies. Plan and its open questions:
   `PLAN.md`, Phase 3.
