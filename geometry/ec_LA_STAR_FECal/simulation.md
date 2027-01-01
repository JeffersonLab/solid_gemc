# GEMC model of the STAR FCS ECal LAEC (`solid_star_fecal`)

How the detector is built in GEMC, what is and is not simulated, and what a hit means. Facts about the real modules and
their sources are in `module_spec.md`, the layout choice in `layout.md`, decisions in `PLAN.md`, the history in `log.md`.
Figures: `simulation_figs.py` → `simulation_figs/`. Last updated 2026-12-21.

## 1. Summary

| Item | Value |
|---|---|
| Detector name (GEMC), bank, hit process | `solid_star_fecal`; bank id 350; hit process `solid_star_fecal` (`source/2.9/hitprocess/`) |
| Variations | `module` (1 module, 4 towers), `block3x3` (9 modules, 36 towers), `L2` (326 modules, 1304 towers; the baseline), `L1` (308 modules, 1232 towers; the grid layout) |
| Tower | 5.542 × 5.542 cm face, pitch 5.572 cm (gap 0.03), box 38.934 cm long (stack 37.734 + plates 1.2) |
| Module | 2 × 2 towers, pitch 11.144 cm; not a volume (section 3) |
| Readout unit | one tower, own id = 1000 × module + 10 × tower |
| z (L2, global) | upstream face −62.818, stack −60.718 to −22.984, downstream end −8.484 cm |
| Depth | 18.1 X0, about 0.9 λ (stack); about 0.07 X0 of plates at each end |
| Sensitive | scintillator only; Birks-quenched energy also stored |
| Not modelled | WLS fibers, fiber loops, light guides, SiPMs, FEE, photostatistics, module skins, frames, support |

## 2. One tower

![GEMC tower along z, and a zoom on the upstream end](simulation_figs/tower_side.png)

Going downstream (target at z = −350 cm upstream), each tower is:

| Part | Thickness (cm) | Material | In GEMC | Source |
|---|---|---|---|---|
| fiber-loop end | 1.5 | air | empty space in the mother | PHENIX drawing (NIM A 499 Fig. 1); user default 2026-12-18; variants in `layout.md` §6 |
| steel plate | 0.1 | G4_Fe | daughter of the tower, not sensitive | STAR `WcalGeo1.xml` block `WFST` (`DZFrontSteel`) |
| plastic plate | 0.5 | G4_PLEXIGLASS | daughter of the tower, not sensitive | STAR `WBPL` (`DZBackPlastic`; STAR: plastic of density 1.18) |
| stack | 37.734 | 66 × (paper 0.012 + scintillator 0.4 + paper 0.012) + 65 × Pb 0.15 | tower box material = scintillator (sensitive); paper and lead are daughters, not sensitive | STAR `WcalGeo1.xml` (`WSCI`, `WPAP`, `WPBP`); PHENIX NIM A 499 Table 1 |
| steel plate | 0.1 | G4_Fe | daughter, not sensitive | `WFST` |
| plastic plate | 0.5 | G4_PLEXIGLASS | daughter, not sensitive | `WBPL` |
| readout end | 13.9 | air | empty space in the mother | STAR "space at front (FEEBds)" 13.90 cm |

- **Scintillator:** G4_POLYSTYRENE (PHENIX: polystyrene with 1.5 % PT + 0.01 % POPOP). STAR's simulation uses an
  effective material of density 1.18 instead; not used.
- **Paper:** `SL_starfecal_paper`, cellulose C6H10O5 at 0.6 g/cm³ (STAR WCAL_Paper: density 0.6).
- **Lead:** G4_Pb. **Steel:** G4_Fe (STAR "Iron").
- **Plates:** STAR's simulation puts one 0.1 cm steel and one 0.5 cm plastic plate at **both** ends of the stack
  (`WcalGeo1.xml` lines 214–233), in the order kept here: steel next to the stack on the readout side, plastic next to
  it on the loop side. They are **not confirmed as hardware**: PHENIX papers describe no per-module plates; STAR's photo
  of the refurbished ECal shows a black front plate on the readout side (`module_spec.md`). Kept as in STAR.
- **Fiber-loop end upstream, readout downstream** (user, 2026-12-18): only the passive fiber loops sit in front of the
  absorber; the SiPMs face away from the target.

## 3. Volumes and how they are copied

```
solid_star_fecal_0mother          air Tube, R 69.5–141.5 cm (L2; L1 70.1–141.5), z −62.818 to −8.484
├─ _1tower                         original tower (module 1, tower 1): polystyrene box, SENSITIVE, "id manual 1010"
│  ├─ _2paper, _2pb                paper sheet 1, lead plate 1 (originals, not sensitive)
│  ├─ _2plast_u, _2steel_u         upstream plastic and steel plates (originals, not sensitive)
│  ├─ _3paper_<k>, _3pb_<k>        CopyOf paper (k = 2..132) and lead (k = 2..65)
│  └─ _3plast_d, _3steel_d         CopyOf the plates, downstream end
└─ _4tower_<id>                    CopyOf _1tower for the other 1303 towers, each "id manual <id>"
```

- **Why the tower is the sensitive volume.** A GEMC hit gets its id from the volume the step is in. `CopyOf` reuses
  the original's logical volume, so the daughters of every copy carry the original's names and ids. If the scintillator
  tiles were sensitive daughters, every tower would report tower 1's id. Making the copied tower box itself the
  sensitive volume (scintillator material, absorber and plates as non-sensitive daughters) gives each tower its own id
  through `id manual`. The old SoLID EC (`../ec_segmented_moved`) is built the same way: a sensitive polystyrene
  hexagonal module with lead and other layers as daughters, copied with `id manual`. (GEMC's other way, `ncopy`
  identifiers, reads the copy number of a mother volume at run time and is what `../ec_FA_sPHENIX_EMCal` uses for
  sector > block > fiber; it would also work here, but with the tower as the sensitive volume it is not needed.)
- **Why there is no module volume.** With `id manual`, the four towers inside a copied module would share the
  original module's ids; `ncopy` identifiers would avoid that, but a module level would save at most the ~2 MB the
  tower copies cost (see Memory). STAR also has no module box: `WcalGeo1` places each tower (`WTOW`) directly in one box
  per side (`WMOD`), with only 0.03 cm gaps.
- **Memory.** Every copy shares the original's logical volume, so the 197 layers (132 paper, 65 lead) and 4 plates exist once in memory.
  Measured with 100 e− at 3 GeV, detector alone: peak memory 142 MB (old LAEC 150 MB), output 0.28 MB (old 1.54 MB).
  Where it goes (gemc process only, 2026-12-21, `study/ec_la_star/memrun_summary.txt`): gemc with no detector 82-84 MB; with
  one module 126 MB; with all 1304 towers 128 MB (the copies cost about 2 MB); after 100 events 140 MB. Of the ~44 MB the
  detector adds at start-up, about 35 MB is Geant4's hadronic data for lead (FTFP_BERT; with EM physics only, lead adds
  3 MB), the ~200 layer volumes about 3 MB, paper, steel and plastic about 2 MB. So the geometry cannot be made much
  cheaper: lead is needed, and in a full SoLID run the forward EC and baffles already carry lead, so the cost is paid once.
  Before 2026-12-21 the plates were 5216 separate placements (151 MB, 6718-line geometry file; now 1506 lines).
- **Build order.** GEMC builds volumes in alphabetical order, and a copy built before its original crashes, hence the
  digit prefixes `_0` … `_4`.

## 4. Placement and readout ids

![one module in lab x-y with its tower ids](simulation_figs/module_ids.png)

- **Tower t in module m:** 1 (−x, −y), 2 (+x, −y), 3 (−x, +y), 4 (+x, +y) in the lab frame, at the module centre
  ± pitch/2.
- **Hit id = 1000 × m + 10 × t** (user, 2026-12-19). Example: 93020 is module 93, tower 2. Every tower has its own id;
  ids are unique (checked, section 7).
- **Module m** is row m of `layout/L2_modules.csv` counted from 1 (the csv's `module` column counts from 0). Centres
  are in the parameters file as `mod<m>_x`, `mod<m>_y`.

![L2 module numbers](simulation_figs/L2_module_numbers.png)

- **L2:** 326 of the 374 STAR modules in horizontal rows around R 70–140 cm (`layout.md`; Gate 1, user 2026-12-19;
  the other 48 are spares for other use).
- **L1:** 308 modules on one aligned grid, as the STAR walls (`layout.md` section 5; kept for comparison, built in GEMC
  2026-12-21). Same tower, same numbering rule (module m = row m of `layout/L1_modules.csv` + 1, ids 1010–308040).

![L1 module numbers](simulation_figs/L1_module_numbers.png)

## 5. Hits: definition, hit process, bank

**Hit definition** (`solid_star_fecal_hit.pl`):

| Setting | Value | Why |
|---|---|---|
| identifiers | `id` | the tower id from `id manual` |
| signalThreshold | 0 | keep every tower with energy; thresholds belong to the analysis |
| timeWindow | 1 s | one hit per tower per event. With 1000 ns, late neutron steps (> 1 µs) made extra hits of the same tower with no in-window energy |
| prodThreshold | 0.7 mm | production cut in the sensitive volume, as the FAEC |
| maxStep | 1 mm | step limit in the scintillator. The 4 mm tiles already limit the steps; the old EC uses 1 cm. A 1 cm test is open |

**Hit process** (`source/2.9/hitprocess/solid_star_fecal_hitprocess.cc`, registered in `SConstruct` and
`hitprocess/solid_hitprocess.h`). Per tower, summing the steps with time 0–100 ns (parameters `star_fecal_time_min`,
`star_fecal_time_max`):
- `edep`: deposited energy in the scintillator;
- `edepB`: the same with Birks quenching per step, edep / (1 + kB · edep / dx), kB = 0.126 mm/MeV (parameter
  `star_fecal_birks_kB`; polystyrene, Geant3 BIRK2 0.013 g/cm²/MeV as in STAR); neutral steps are not quenched;
- energy-weighted `t`, `x`, `y`, `z` (global; truth only, a real tower does not measure them);
- `nsteps`.
- The hit process stops the job if a parameter is missing, so the detector's parameters file must be loaded.

**Bank** `solid_star_fecal` (id 350), one entry per tower with energy:

| Variable | Index | Meaning |
|---|---|---|
| edep | 1 | MeV, scintillator, 0–100 ns |
| edepB | 2 | MeV, Birks-quenched (the light the SiPMs see, before photostatistics) |
| t | 3 | ns, edep-weighted |
| x, y, z | 4–6 | mm, edep-weighted, global |
| nsteps | 7 | steps in the hit |
| id | 98 | 1000 × module + 10 × tower |
| hitn | 99 | hit number |

## 6. What is not simulated, and what stands in for it

| Missing | Effect | Stand-in |
|---|---|---|
| WLS fibers (user: none, as STAR and the old LAEC) | 36 fibers of 1 mm per tower, about 1 % of the face (scintillator replaced by fiber); light transport | none; the tower sums its scintillator energy |
| Photoelectron statistics, light-collection non-uniformity, calibration spread, SiPM and electronics noise | the real resolution is worse than the simulated 3.9 % at 3 GeV | analysis smearing to PHENIX's beam test 8.1 %/√E ⊕ 2.1 % (`study/ec_la_star/epi.C`) |
| Fiber loops, light guides, SiPM boards, FEE, cables | material in front of (loops) and behind (readout) the absorber | air in the 1.5 and 13.9 cm end regions |
| Module skins, frames, support, cooling | material and steel in the 1.4 T field | none (`module_spec.md`: steel content unknown) |

## 7. Validation (2026-12-19 to 2026-12-21)

- Overlaps: none (current build: `module` 1015 checks, `L2` 264915, `L1` 250299).
- Ids: in range, no duplicates within an event; aimed e− land in the tower predicted by a straight track.
- Scintillator energy / beam energy: 0.211–0.215 for 1–4 GeV e− (Birks 0.204–0.208); PHENIX GEANT 0.19, STAR 0.20.
- Simulated resolution (3 × 3 modules, 0°): 6.0 / 4.8 / 3.75 % rms at 1 / 2 / 4 GeV.
- Runs and macros: `study/ec_la_star/result.md`.

## 8. Theta coverage from the target

Straight tracks from a point vertex (`theta_coverage.py [z_vertex]`, 0.5° steps, φ in 0.25° steps). "Hit" = the track
crosses lead/scintillator; depth = Pb/scint path length in X0 (X0eff 2.06 cm). No field, so this holds for photons and
as a geometric guide for charged tracks.

| θ from z = −350 cm (He3 target centre) | fraction of φ that hits | ≥ 16 X0 | median depth |
|---|---|---|---|
| 12.5° | 0.22 | 0 | 0 |
| 13.0° | 0.69 | 0 | 3.4 X0 |
| 13.5° | 0.91 | 0.01 | 9.5 X0 |
| 14.0° | 0.99 | 0.44 | 15.1 X0 |
| 14.5° | 1.00 | 0.75 | 18.7 X0 |
| 15.0° | 1.00 | 0.93 | 18.8 X0 |
| **15.5–22.0°** | **1.00** | **0.99–1.00** | 18.8–19.6 X0 |
| 22.5° | 1.00 | 0.81 | 19.6 X0 |
| 23.0° | 1.00 | 0.54 | 16.7 X0 |
| 23.5° | 1.00 | 0.15 | 12.7 X0 |
| 24.0° | 1.00 | 0 | 8.9 X0 |
| 24.5° | 0.86 | 0 | 5.3 X0 |
| 25.0° | 0.63 | 0 | 1.7 X0 |
| 25.5° | 0.30 | 0 | 0 |
| 26.0° | 0 | 0 | 0 |

- **Full depth (≥ 16 X0 for over 90 % of φ): 15–22.5° from z = −350 cm.** Some absorber: 12.5–25.5°.
- "1.00" is 0.997 in the scan: the four φ = 0°, 90°, 180°, 270° run exactly along a 0.03 cm tower gap.
- The outer edge loses depth before the inner one: tracks spread outward with depth and leave the outer modules through
  their side (`layout.md`).
- The He3 cell is 40 cm long. Full depth (≥ 16 X0 for over 90 % of φ) from its ends: about 14–21° from z = −370 cm,
  about 16–23.5° from z = −330 cm.

## 9. Using it

Regenerate the tables (parameters on the host, then the perl driver in the container; the container shell is tcsh):

```
python3 -I gemc_tables.py L2          # also: module, block3x3, L1
bin/solid-gemc-run exec "cd solid_gemc/geometry/ec_LA_STAR_FECal && ./solid_star_fecal.pl L2"   # or L1
```

A GCard in `study/<name>/` (gemc runs in that folder):

```
<detector name="../../solid_gemc/geometry/ec_LA_STAR_FECal/solid_star_fecal" factory="TEXT" variation="L2"/>     <!-- or "L1" -->
<option name="HIT_PROCESS_LIST" value="solid"/>
```

After changing the hit process, rebuild with `bin/solid-gemc-run build`. The tree in the output ROOT file is
`solid_star_fecal`.
