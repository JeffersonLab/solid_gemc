# GEMC model of the sPHENIX EMCal as the SoLID FA EC (`solid_sphenix_emcal`)

How the detector is built in GEMC, what is and is not simulated, and what a hit means. Facts about the sPHENIX blocks
and sectors and their sources are in `module_spec.md`, the layouts in `layout_pvdis.md`, decisions in `PLAN.md`, the
history in `log.md`. Figures: `simulation_figs.py` → `simulation_figs/`. Last updated 2026-12-22.

## 1. Summary

| Item | Value |
|---|---|
| Detector name (GEMC), bank, hit process | `solid_sphenix_emcal`; bank id 340; hit process `solid_sphenix_emcal` (`source/2.9/hitprocess/`) |
| Variations | `sector` (one z > 0 sector in the sPHENIX frame), `P1back`, `P2back`, `P3back` (64 sectors each, the PVDIS layouts of `layout_pvdis.md` with the readout back; rebuilt 2026-12-22); each also `_nofiber`. Readout front and the PVDIS position are gcard options (section 8) |
| Sector | 96 blocks (24 η rows × 4 φ) in its stainless box; two versions, z > 0 and its mirror image z < 0 (section 2) |
| Block | W/epoxy absorber, 12.98–14.71 cm long (18.6–21.1 X0, X0 = 0.698 cm), 2668 scintillating fibers |
| Readout unit | one tower = a quarter of a block (2 × 2 per block, 667 fibers each); id = 10000 × sector + 10 × block + tower |
| Position (P1–P3) | default: the SIDIS FA EC position, box fronts at z = 439.182 cm (the old SIDIS EC front), boxes 439.18–464.75 cm (P1, P2) or 439.18–502.52 cm (P3, two arcs per arm, 63 cm deep) (user, 2026-12-21). PVDIS position (box fronts at the old PVDIS EC front, 332.18 cm): gcard shift z −107 cm |
| Mother | `solid_sphenix_emcal_0zmother`, air, follows the EC outline (union of the sector boxes, each + 1 mm); its origin is on the beam axis at the middle of the box z range (z = 451.967 cm for P1/P2, 470.849 cm for P3). Moving or turning it in the gcard moves the whole EC (section 3) |
| STAR corner modules (P2, P3) | separate detector `solid_sphenix_emcal_star` (variations `P2back`, `P3back`): the 48 spare STAR FCS ECal modules in the hole corners, towers as `../ec_LA_STAR_FECal`, hit process and bank `solid_star_fecal` (id 350); section 10 |
| Sensitive | fiber cores only; Birks-quenched energy also stored |
| Not modelled | light guides, SiPMs, electronics, cables, the sawtooth support inside the box, light collection, photostatistics (section 6) |
| Colours | sector boxes by sPHENIX half: z > 0 blue `3a6ea5`, z < 0 orange `d08a3a`; all blocks grey `666666`; fibers `ffff00` (user, 2026-12-21). The half is on the boxes because the z < 0 blocks are copies of the z > 0 originals and share their logical volume, hence their colour, while the two box originals are separate volumes. The 3D views use the same colours, boxes translucent (`3D/`) |

## 2. One sector, one block, one tower

![block numbers in a sector](simulation_figs/sector_blocks.png)

- **Sector:** 24 η rows × 4 φ blocks = 96 blocks, built from the sPHENIX 2023 production geometry (XML
  `Geometry_2023ProjTilted`, `PHG4FullProjTiltedSpacalDetector.cc`; `module_spec.md`). Block number
  4 × (row − 1) + φ + 1; row 1 sits at η = 0, which is piece 1 at the hole in the layouts.
- **Two tilts:** polar tilt along the sector, 0° (rows 1–3) to 46.5° (row 24); azimuthal lean −9° across it (the four
  φ blocks at −13.2, −10.4, −7.6, −4.8°).
- **Two versions:** a z < 0 sector has the polar tilt mirrored and the same φ lean, so it is the mirror image of a z > 0
  sector. That is what keeps a sPHENIX sector pair straight across η = 0. The blocks themselves are not different: every
  z < 0 block equals its z > 0 partner turned 180° about its axis (22 distinct block shapes in all). Stock: 32 of each.
  In GEMC each version is one original (`p`, `m`), and its blocks have their own colour.
- **Sector box:** SS310 (`SL_sphemc_SS310`, 8.0 g/cm³), wall 0.0762 cm, the real footprint (171.5 cm long, tilted 9°
  with the blocks, as in the sPHENIX simulation; decision 13), air inside.

![block row 1 seen along its fibers, by tower](simulation_figs/block_towers.png)

| Part | Material | In GEMC | Source |
|---|---|---|---|
| absorber | `SL_sphemc_W_Epoxy`, 12.18 g/cm³, W 0.969 / C 0.029 / H 0.002 by mass | block G4Trap, not sensitive | sPHENIX `PHG4Reco.cc` (Spacal_W_Epoxy) |
| fiber cladding | G4_PLEXIGLASS, outer radius 0.0235 cm | Tube, daughter of the block, not sensitive | XML fiber parameters |
| fiber core | G4_POLYSTYRENE, radius 0.022 cm | Tube, daughter of the cladding, **sensitive** | XML `fiber_core_diameter` |

- **Fibers:** 2668 per block, placed as sPHENIX does (`PHG4FullProjTiltedSpacalDetector`: weighted positions on the
  two end faces, shortened by the fiber radius, all trimmed to the shortest length). Fiber fraction 0.186 (sPHENIX 0.186).
- **Towers:** each fiber feeds tower 1 + subx + 2 × suby, the sPHENIX sub-tower map (2 × 2 per block, 667 fibers each).
  A tower is not a volume: its fibers carry its number in their copy number (section 3). Towers are numbered in the
  z > 0 block's frame: a z < 0 block is the z > 0 block turned 180° about its axis (both halves use the same block
  types, as in sPHENIX), so in z < 0 blocks tower 1 is the corner that the z > 0 frame calls 1 after the turn. Before
  2026-12-21 (option 2) the z < 0 blocks had their own fibers and tower t there is tower 5 − t now.

## 3. Volumes and how they are copied

```
root
└─ _0zmother                       P* variations only: G4_AIR, invisible, at (0, 0, mother_z), no rotation (451.967 cm P1/P2, 470.849 cm P3)
   ├─ _1sphSECa_<p|m>              SS310 G4Trap: sector box original (p: z > 0, m: mirror), ncopy = sector id
   │  └─ _1sphSECa_<p|m>_in        air G4Trap: box inner volume
   │     ├─ _2sphBLKa_p<row>       W/epoxy G4Trap: block original (φ 0) of each of the 24 rows, ncopy = block (z > 0 only)
   │     │  ├─ _3sphFIBa_p<row>     PMMA clad Tube, ncopy = 10000 × tower + fiber id
   │     │  │  └─ _4core_p<row>     polystyrene core, SENSITIVE (solid_sphenix_emcal)
   │     │  └─ _6sphFIBb_p<row>_<fid>   CopyOf the clad (2667 per block)
   │     └─ _5sphBLKb_<p|m><row>_<φ>   CopyOf the z > 0 block original: φ 1–3 in p; all four φ in m, turned 180° about
   │                                  the block axis (option 2, 2026-12-21), ncopy = block
   └─ _7sphSECb_<sector>           CopyOf a sector box original for every other sector, ncopy = sector id
_0anchor, _0env_<i>, _0uni_<i>     Components of the mother's solid (not placed)
```
The `sector` variation has no mother: its sector box sits in root, in the sPHENIX frame.

- **The mother** (user, 2026-12-21: one air volume close to the EC outline, so that it does not touch other
  detectors and the whole EC can be moved or turned from the gcard).
  - Its solid is a union of one *envelope* per sector: the sector box's G4Trap with every half-length 1 mm larger,
    at the sector's placement. So the mother follows the outline everywhere; the gaps between boxes (≥ 0.5 cm) and the
    central hole stay outside it.
  - A boolean solid takes the frame of its first operand, and a gcard rotation turns a volume about its frame origin.
    The union therefore starts from a tiny anchor (G4GenericTrap, 2 mm, inside sector 1) whose frame is on the beam
    axis at the middle of the box z range. The mother sits there with no rotation, so a gcard rotation turns the EC
    about the vertical axis through (0, 0, mother_z) and the box z range maps onto itself.
  - Clearances at the default position (from `gemc_tables.py`, which asserts them; 2026-12-22 layouts): envelopes reach
    R ≥ 102.3 cm (P1), 110.5 cm (P2), 118.8 cm (P3), against the magnet endcap nose cone (R 85 cm, the beamline inside
    it); y ≥ −290.0 cm (P1), −282.2 cm (P2), −293.6 cm (P3), against the hall floor 300 cm below the beamline (user,
    2026-12-21); front at z = 439.08 cm, against the SIDIS MRPC back face at 436.4 cm. P3's boxes reach z = 502.5 cm. The magnet endcap iron (R 270–285 cm in `magnet_moved` v4) is not respected:
    the user expects it not to exist (`layout_pvdis.md` section 8).

- **Ids from copy numbers.** The hit's identifiers are `sphSEC ncopy 0 sphBLK ncopy 0 sphFIB ncopy 0`: GEMC takes the
  copy number of the outermost volume whose name contains each token. A `CopyOf` sector keeps its own copy number, and
  so do the block copies inside it and the clad copies inside each block, so a step in any core gets (sector, block,
  10000 × tower + fiber).
- **One hit per tower.** The hit process keeps only the tower (`processID`: clad code / 10000). GEMC keys hits on the
  identifier vector, so all 667 fibers of a tower merge into one hit.
- **Memory.** `CopyOf` reuses the original's logical volume, so only 24 block originals with their fibers are built
  (the z > 0 rows; the z < 0 blocks are turned copies of them): 64,032 fiber placements per layout and for `sector`.
  Measured on P1back with 2000 geantinos (`study/ec_fa_sphenix/memwatch.sh`, `mem_runs.txt`): peak resident memory
  285 MB (448 MB with the z < 0 originals, before 2026-12-21), peak virtual 742 MB (904 MB); 21 s before the first
  event (37 s before); a 3 GeV e− then takes about 0.4 s, a geantino about 5 ms.
- **Build order.** GEMC builds volumes in alphabetical order, and a copy built before its original crashes, hence the
  digit prefixes `_1` … `_7`.
- **Size.** The generator writes its own compact lines (2026-12-21): the same 18 fields as GEMC's `print_det`, without
  its fixed-width padding, numbers with 9 significant digits, and description `-` on `CopyOf` lines. The files with
  fibers are 15 MB (`sector`, P1back, P2back), against 32 and 64 MB before (30 MB for P1back/P2back with the compact
  lines alone; the compact lines did not change the load time, dropping the z < 0 originals did).
  All geometry files, fibers included, are in git as the full geometry record (user, 2026-12-21); the fiber dumps
  are too. `_nofiber` files serve overlap checks and 3D exports. Regenerate: section 8; every file: section 9.

## 4. Placement and readout ids

![P1back sector numbers](simulation_figs/sector_numbers_P1back.png)

- **Rebuilt 2026-12-22** from the layouts of `layout_pvdis.md` (64 sectors each; P2 with its arms slid, STAR modules in
  the P2/P3 hole corners as the separate detector of section 10), and P3back added. Before that, P1back and P2back held
  the earlier P1 and P2 (56 sectors, P2 with a 230 × 230 cm square hole): every GEMC run in `study/ec_fa_sphenix` up to
  2026-12-21 (the e−/π− scans in its `result.md`) used those; the tower tables of those runs are kept as
  `towers_*_56sec.txt` there.
- **P3's boxes are 2 µm smaller** on every G4Trap half-length (`BOX_SHRINK` in `gemc_tables.py`). P3's arcs keep the
  native sPHENIX spacing, where neighbouring boxes share a wall plane (layout clearance 0, against 0.5 cm between all
  boxes in P1 and P2); the rounding of the tables then made Geant4 report overlaps of 0.06–0.24 µm between 88
  neighbour pairs (run 20261222-063802-1fc5c9). The SS310 wall stays 0.0762 cm minus 2 µm.
- **Sector placement:** from the layout piece tables (`layout/pvdis/<layout>_readoutback_pw_boxreal_pieces.csv`,
  made by `layout_study.py` for the PVDIS EC front). `gemc_tables.py` fits each sector's rigid transform to the layout
  (Kabsch; box corners reproduce the layout to 1e-5 cm: the pieces table stores rotations to 6 decimals), moves it 107 cm downstream to the SIDIS EC position, and
  writes it relative to the mother (`mother_z`) as `sec<i>_x/y/z`, `sec<i>_ra/rb/rc` in the parameters file.
- **Readout front is the readout-back layout turned as a whole** (180° about the vertical axis), done in the gcard.
  Since 2026-12-21 the layout study's `front` layouts are made the same way, so `layout_pvdis.md`'s readout-front
  numbers describe what GEMC runs. GEMC runs before 2026-12-21 with `P1front`/`P2front` used re-packed front layouts.
- **Sector number** i = position in the layout table, counted from 1 (figure above; P2back, P3back with the STAR
  corner module numbers: `simulation_figs/sector_numbers_P2back.png`, `sector_numbers_P3back.png`). Map with side, arm, bar and box centre: `solid_sphenix_emcal__sectors_<var>.csv`.
- **Hit id = 10000 × sector + 10 × block + tower** (user, 2026-12-19). Example: 120342 is sector 12, block 34
  (row 9, φ 1), tower 2.

## 5. Hits: definition, hit process, bank

**Hit definition** (`solid_sphenix_emcal_hit.pl`):

| Setting | Value | Why |
|---|---|---|
| identifiers | `sector block tower` | from the copy numbers (section 3) |
| signalThreshold | 0 | keep every tower with energy; thresholds belong to the analysis |
| timeWindow | 1000 ns | all steps of a tower in one event form one hit; the 0–60 ns window is applied per step in the hit process |
| prodThreshold | 0.7 mm | Geant4 default, which sPHENIX keeps |
| maxStep | 0.044 mm | sPHENIX `fiber_core_step_limits` = core diameter / 10 |

**Hit process** (`source/2.9/hitprocess/solid_sphenix_emcal_hitprocess.cc`, registered in `SConstruct` and
`hitprocess/solid_hitprocess.h`). Per tower, summing the steps with time 0–60 ns (parameters `sphenix_emcal_time_min`,
`sphenix_emcal_time_max`; the sPHENIX cell timing window):
- `edep`: energy deposited in the fiber cores;
- `edepB`: the same with Birks quenching per step, edep / (1 + kB · edep / dx), kB = 0.07943 mm/MeV (parameter
  `sphenix_emcal_birks_kB`; sPHENIX, Geant4 G4_POLYSTYRENE, as in `PHG4SpacalSteppingAction`); neutral steps are not
  quenched;
- energy-weighted `t`, `x`, `y`, `z` (global; truth only, a real tower does not measure them);
- `nsteps`.
- The hit process stops the job if a parameter is missing, so the detector's parameters file must be loaded.

**Bank** `solid_sphenix_emcal` (id 340), one entry per tower with energy:

| Variable | Index | Meaning |
|---|---|---|
| edep | 1 | MeV, fiber cores, 0–60 ns |
| edepB | 2 | MeV, Birks-quenched (the light produced, before light collection and photostatistics) |
| t | 3 | ns, edep-weighted |
| x, y, z | 4–6 | mm, edep-weighted, global |
| nsteps | 7 | steps in the hit |
| id | 98 | 10000 × sector + 10 × block + tower |
| hitn | 99 | hit number |

## 6. What is not simulated, and what stands in for it

| Missing | Effect | Stand-in |
|---|---|---|
| Light guides, SiPMs, electronics, cables (user, 2026-12-19) | material behind the blocks (readout back) or in front of them (readout front): sPHENIX estimates about 0.1 X0 | none; the box interior is air |
| Sawtooth support, cooling inside the box | material, mostly behind the blocks | none |
| Light collection (sPHENIX: a light-collection model, `Prototype3Module.xml`) | non-uniform response across a tower | none; the tower sums its core energy |
| Photostatistics (sPHENIX: about 500 photoelectrons/GeV), pedestals, zero suppression, tower calibration | the real resolution is worse than the simulated one | none yet; an analysis smearing is open |
| sPHENIX clustering (template clusterizer) | how towers form a cluster | the analysis (`study/ec_fa_sphenix/ep_sep.C`) uses towers directly |
| Magnet endcap iron at R = 270 cm, other SoLID detectors | the layouts cross the iron (`layout_pvdis.md` section 8) | tests run the detector alone, no field |

## 7. Validation (2026-12-19, colours 2026-12-21, rebuild 2026-12-22)

- Overlaps (Geant4, `_nofiber`): `sector` 196 checks, each layout 5738 checks: none.
- Fibers (`fiber_check.py sector`): 2668 per block, 667 per tower; clearance to the block sides and ends at least
  0.011 cm beyond the needed margin; fiber axes at least 0.097 cm apart (0.047 needed); fiber fraction 0.186. All pass.
- Geantino along the most tilted fiber of a block: one hit with the expected id, one step in the core (checks the
  rotation convention).
- 1 GeV e− from the sPHENIX IP into one sector: ids unique per event, the largest hit in the aimed block; sampling
  fraction 0.0222 (sPHENIX about 2.0–2.3 %).
- P1back, 2 GeV e− from the PVDIS target at blocks of both originals and of copies of each: ids decode to the aimed
  sector and block (or the next row), no duplicates; sampling fraction 0.0199–0.0209.
- 3 GeV e−/π− test (P1, P2, both readouts): sampling fraction 0.019–0.021 (back), 0.021–0.024 (front); σ/E 5.7–7.0 %
  (back), 6.2–7.5 % (front), edep only. Runs and results: `study/ec_fa_sphenix/result.md`.
- 2026-12-21, air mother (`study/ec_fa_sphenix`: `make_ovl.sh`, runs in `ovl_runs.txt`), Geant4 overlap check,
  `_nofiber`:
  - P1back moved to the PVDIS position and turned to readout front by the gcard (GEMC log: mother "displaced by
    (0,0,-107) cm", "rotated by (0,180,0) deg"): 5740 volumes checked, mother included, no overlap. P2back at its
    default (SIDIS) position: the same. The sectors' placement in the mother is the same in every configuration.
  - `script/helia_JPsi_LH2_full.gcard` (magnet CLEOv10 without endcap, extended HGC, MRPC, SPD, separated GEMs, J/ψ
    beamline, STAR FECal) with P2back_nofiber at its default position: 284,693 volumes checked; the mother is OK. The
    6 overlaps reported are inside the HGC (`hgc_moved_ext` mirror 1 / block 1 and mirror 16 / block 16, 0.13–6.7 mm),
    not involving this detector.
  - Tower positions: `tower_pos.py P1back --pvdis` (and P2back) reproduce the tables of the runs before the change
    exactly.
  - Not run (user: not critical): the full stock SIDIS/PVDIS gcards, an e− run through the moved and turned mother, and
    the speed of the union mother.
- 2026-12-21, compact writer (`study/ec_fa_sphenix`, runs in `ovl_runs.txt`):
  - all 6 geometry files compared field by field with the padded ones: the same volumes in the same order, identical
    text fields, numbers within 2e-7 (cm or rad), i.e. 9 significant digits;
  - 2000 geantinos from the origin (θ 10–35°, φ 0–360°, `RECORD_PASSBY`) through P1back, old against new file
    (`geo_geantino_{old,new}.gcard`, `cmp_geantino.C`): every event's hit list identical (tower ids, 47,409 fiber-core
    steps) identical (the hit positions are energy-weighted, so a geantino gives none to compare);
  - option 2 (z < 0 blocks as turned copies of the z > 0 blocks): `gemc_tables.py` asserts that each z > 0 block
    (as built, planar) turned 180° lands on its z < 0 partner: within 2.45e-5 cm for all 96 blocks; the fibers agree
    to about 1e-7 cm and 1.3e-6 rad (sPHENIX's own construction per half). Tower tables: z > 0 sectors identical, z < 0
    sectors identical within 1 µm after t -> 5 - t. Geantinos (the same 2000, old option-1 file against the new one,
    `cmp_geantino.C` with the t -> 5 - t map): 1997 of 2000 events identical in tower ids and fiber-core step counts;
    in the other 3, all tower ids agree and a few fiber-core step counts differ by 1 (a geantino grazing a fiber edge
    that moved by < 0.3 µm). `sector` is byte-identical (it has no z < 0 half).
  - e− showers are not a geometry check: with identical files and seed GEMC repeats itself exactly, but the 2 nm
    rounding changes one step somewhere and the shower then takes another random path.
- 2026-12-21: the block colours changed to the two halves' colours; all other columns of the 8 layout geometry files,
  and the fiber dumps, hit and materials files, are unchanged (compared before and after).

- 2026-12-22, rebuilt P1back, P2back, P3back (64 sectors) and the STAR corner modules (`study/ec_fa_sphenix`:
  `make_ovl.sh`, `make_star_tests.sh`, `make_chk64.sh`; runs in `ovl_runs.txt`):
  - Geant4 overlap check, `_nofiber`, default position: P1back (20261222-060946-56d7c2) and P2back
    (20261222-062338-6df3d5, the slid arms 0.5 cm apart) 6532 volumes each, no overlap. P3back first gave 88
    overlaps of 0.06–0.24 µm between neighbours in an arc (20261222-063802-1fc5c9; section 4, "P3's boxes"); with
    the boxes 2 µm smaller, none (20261222-064706-a7d3d4).
  - With the STAR corner modules (`ovlstar_*`), P2 and P3, each at the SIDIS position with readout back and at the
    PVDIS position with readout front: 45,711 volumes each (sectors, 192 towers with their layers, both mothers), no
    overlap (20261222-065458-96ad02, -065549-f4c475, -065641-079e45, -065733-10a7e8).
  - Hits on towers (`chk_mother.C`, `towers_<P>back_<config>.txt` from `tower_pos.py`): 3 GeV e− from (0, 0, −350) cm
    at θ 14°, φ 10° (a z > 0 bar) and 40° (a z < 0 bar), 30 each, P1–P3 at the SIDIS position with readout back, and
    P2, P3 at the PVDIS position with readout front: every hit id is in the tower table and every hit's
    energy-weighted position lies within 17.0–18.7 mm of its tower axis (half-diagonal 18.9 mm). This covers 2–3
    sectors per layout; the geantino sweep below covers all. Esum/p 0.020–0.022 except P2 at φ 10° (0.0146; the
    layout ray trace gives 8.3 X0 of blocks on the aimed line and 0–19 X0 within 2 cm of it: the aim is at the edge of
    a slot between two bars), P3 at φ 40° (0.0178; the line crosses 19.7 X0, not traced) and P3 at φ 10° (0.0194).
  - STAR corner modules with the LAEC (`ec_LA_STAR_FECal` L2) loaded too (`hitstar_P2`, `hitstar_P3`: 20 e− at 3 GeV
    aimed at corner module 1): GEMC accepts the repeated hit, bank and material definitions; one `solid_star_fecal`
    tree holds both; every id decodes (corner modules 1001–1048, and 1 and 6 hits in the LAEC modules 1–374, not
    traced); most energy in module 1001. Scintillator energy 0.19–0.20 of 3 GeV, below the LAEC's 3 × 3 test
    (0.211–0.215); not traced (the aimed module is at the corner tip, with no module beyond it on two sides, and the e−
    enters 10° off its axis). At the PVDIS position with readout front (`hitstar_P2_pvdis_front`,
    20261222-071006-92996e, GEO_VERBOSITY 4) the log shows both mothers displaced by −107 cm and only the sPHENIX
    mother rotated; the hits decode to module 1001 again (0.14 of 3 GeV, not traced; the e− enters the beam-parallel
    module 23.6° off its axis).
  - Geantino sweep (`make_geo_sweep.sh`, `geo_sweep.C`; user 2026-12-21: geometry is checked with geantinos), default
    position, from the origin, `RECORD_PASSBY`: 4000 over θ 10–35° for each layout (20261222-073025-c77344,
    -073137-00bd9c, -073346-0b7922) and 2000 over θ 12–20° for the corner modules of P2, P3 (-073245-b93d44,
    -073452-f20d55). Every hit's readout unit lies on the geantino's straight line: ray to tower axis ≤ 18.6 mm for
    the sPHENIX towers (limit 18.9), ≤ 38.9 mm for the corner towers (limit 39.2, the tower half-diagonal); all 64
    sectors hit in each layout, all 48 corner modules in P2 and P3, no id outside the tables. The same run read with
    the wrong tables (P1's towers, P3's modules) fails: 11,398 of 11,398 sPHENIX hits off, up to 1.24 m, and 2 corner
    hits off (P2 and P3 modules differ by 0.7 cm).
  - `helia_JPsi_LH2_full.gcard` detectors with the new P2back_nofiber (`ovlfull_helia`, 20261222-073739-ddee99,
    285,491 volumes) and with the corner modules added (`ovlfull_helia_star`, 20261222-073948-38545f, 324,670): only
    the 6 known overlaps inside the HGC (mirror/block 1 and 16); every volume of both detectors OK. That gcard loads
    P2back, so it now gets the new P2 (envelopes reach R 110.5 cm, was 120.9), without the corner modules; it was not
    edited.

## 8. Using it

Regenerate the tables (parameters on the host, then the perl driver in the container; the container shell is tcsh,
one variation per call):

```
python3 -I gemc_tables.py sector P1back P2back P3back   # parameters + sector maps (+ STAR corner tables for P2, P3)
bin/solid-gemc-run exec "cd solid_gemc/geometry/ec_FA_sPHENIX_EMCal && ./solid_sphenix_emcal.pl P1back nofiber && ./solid_sphenix_emcal.pl P1back"
bin/solid-gemc-run exec "cd solid_gemc/geometry/ec_FA_sPHENIX_EMCal && ./solid_sphenix_emcal_star.pl P2back"   # P2, P3: corner modules
```

A GCard in `study/<name>/` (gemc runs in that folder), as the e−/π− test uses:

```
<detector name="../../solid_gemc/geometry/ec_FA_sPHENIX_EMCal/solid_sphenix_emcal" factory="TEXT" variation="P1back"/>
<detector name="solid_sphenix_emcal_0zmother">
	<position x="0*cm" y="0*cm" z="-107*cm"/>       <!-- only for the PVDIS position -->
	<rotation x="0*deg" y="180*deg" z="0*deg"/>     <!-- only for readout front -->
</detector>
<option name="HIT_PROCESS_LIST" value="solid"/>
<option name="PHYSICS" value="FTFP_BERT+STD"/>
<option name="PRODUCTIONCUT" value="0.7"/>
```

For P2 and P3 add the STAR corner modules (section 10); they take the same z shift but are never turned:

```
<detector name="../../solid_gemc/geometry/ec_FA_sPHENIX_EMCal/solid_sphenix_emcal_star" factory="TEXT" variation="P2back"/>
<detector name="solid_sphenix_emcal_star_0zmother">
	<position x="0*cm" y="0*cm" z="-107*cm"/>       <!-- only for the PVDIS position -->
</detector>
```

The mother block is a delta on top of the default placement (GEMC applies a gcard `<detector name=...>` position and
rotation to the volume of that name). Leave it out for the SIDIS position with the readout back. The tower positions
for an analysis must use the same transform: `study/ec_fa_sphenix/tower_pos.py <var> [--pvdis] [--front]`.

After changing the hit process, rebuild with `bin/solid-gemc-run build`. The tree in the output ROOT file is
`solid_sphenix_emcal`. 3D views of the geometry: `3D/` (readme.md, "Regenerate the 3D models").

## 9. Files

Every file that a simulation or its analysis uses is kept in git (user, 2026-12-21), fibers and fiber dumps included.
`<var>` is `sector`, `P1back`, `P2back` or `P3back`; `_nofiber` variations have the same files except the fiber dump. The STAR
corner modules' files are in section 10.

**Inputs of the geometry** (this folder)

| File | What it holds | Used by |
|---|---|---|
| `module/sphenix_sector_pair_blocks.csv` | the 192 blocks of one sPHENIX sector pair: G4Trap numbers, corner vertices, fiber counts, rebuilt from the sPHENIX geometry (`module_spec.md`) | `gemc_tables.py`, `layout_study.py` |
| `layout/pvdis/<P>_readoutback_pw_boxreal_pieces.csv` | the layout: one rigid transform per sector (`layout_study.py`, `layout_pvdis.md`) | `gemc_tables.py` |
| `config.dat` | GEMC detector name, factory (TEXT) | `solid_sphenix_emcal.pl` |

**Written by `gemc_tables.py`** (host Python)

| File | What it holds | Used by |
|---|---|---|
| `solid_sphenix_emcal__parameters_<var>.txt` | every number of the model: hit-process constants (Birks kB, time window), fiber radii, box, inner volume and z > 0 block shapes, each block's place in its box, each sector's place (`sec<i>_*`, relative to the mother), the mother and its anchor (`mother_*`, `anchor_*`) | the Perl generator; the hit process at run time (Birks kB, time window); `study/ec_fa_sphenix/tower_pos.py` |
| `solid_sphenix_emcal__sectors_<var>.csv` | sector id → half (side +1 z > 0, −1 z < 0), arm, bar, box centre in the lab (P*: SIDIS position) | `simulation_figs.py` (sector numbers), `cmp_geantino.C` (z < 0 sectors), reading hit ids by hand |

**Written by `solid_sphenix_emcal.pl`** (Perl, in the container; GEMC reads all but the dump)

| File | What it holds | Used by |
|---|---|---|
| `solid_sphenix_emcal__geometry_<var>.txt` | the volumes (section 3), compact lines (section 3, "Size") | GEMC |
| `solid_sphenix_emcal__materials_<var>.txt` | SS310, W/epoxy (`SL_sphemc_*`) | GEMC |
| `solid_sphenix_emcal__hit_<var>.txt` | the hit definition (section 5) | GEMC |
| `solid_sphenix_emcal__bank.txt` | bank 340 and its variables (section 5) | GEMC, evio2root |
| `solid_sphenix_emcal__fiberdump_<var>.txt` | one line per fiber of each block original, block frame: half, row, fiber id, tower, centre x y z (cm), direction × length (cm), length (cm). Since option 2 only z > 0 rows (64,032 lines); `_nofiber` variations have none | `study/ec_fa_sphenix/tower_pos.py` (tower centres and axes), `fiber_check.py`, `simulation_figs.py` |

**Code**

| File | Role |
|---|---|
| `gemc_tables.py` | layout → parameters and sector map; SIDIS shift, mother, z < 0 blocks as turned copies, with asserts |
| `solid_sphenix_emcal.pl`, `solid_sphenix_emcal_{geometry,materials,hit,bank}.pl` | parameters → GEMC files (fibers placed as sPHENIX does) |
| `sphenix_emcal_geom.py` | sPHENIX G4Trap vertex convention (shared by the Python scripts) |
| `fiber_check.py`, `simulation_figs.py` | fiber checks; the figures of this page |
| `source/2.9/hitprocess/solid_sphenix_emcal_hitprocess.{h,cc}` (repository) | the hit process (section 5) |

**In the study folder** (`study/ec_fa_sphenix/`, the analysis side)

| File | What it holds |
|---|---|
| `towers_<var>_<sidis\|pvdis>_<back\|front>.txt` | per tower: id, centre x y z (mm), axis direction, half length (mm), in the lab frame of that run configuration; made by `tower_pos.py` from the parameters and the fiber dump. `towers_*_56sec.txt`: the same for the 56-sector P1/P2 of the runs up to 2026-12-21; older `towers_P1back.txt`, `towers_P1front.txt`, … belong to the runs before the mother (2026-12-21) |
| `runs/<id>/` | each run's frozen gcard, `config.json`, `log.txt`, output; not in git (workspace rule) |

## 10. STAR corner modules (`solid_sphenix_emcal_star`, P2 and P3)

The 48 spare STAR FCS ECal modules (`layout_pvdis.md` section 6: 12 per hole corner, the tip block symmetric about
the corner diagonal) are a second GEMC detector next to `solid_sphenix_emcal` (2026-12-22).

| Item | Value |
|---|---|
| Detector, variations | `solid_sphenix_emcal_star`; `P2back`, `P3back` (the corner modules of that layout) |
| Tower, materials | as `../ec_LA_STAR_FECal` (`simulation.md` there, section 2): 5.542 cm square, 0.6 cm of plates at each end of a 37.734 cm stack of 66 scintillator tiles (sensitive, G4_POLYSTYRENE) with paper and 65 lead plates; ported unchanged |
| Hit process, bank | `solid_star_fecal`, bank id 350, the same as the LAEC: the hit, bank and paper-material definitions are repeated unchanged (`solid_sphenix_emcal_star_defs.pl`), as the SoLID FA and LA EC both define `solid_ec`. A run with both detectors fills one `solid_star_fecal` tree |
| Ids | 1000 × module + 10 × tower, tower 1–4 as the LAEC (−x−y, +x−y, −x+y, +x+y); corner module k (1–48, the row of `layout/pvdis/<P>_readoutback_pw_boxreal_star.csv`) has module number 1000 + k, so its ids (1,001,010–1,048,040) never collide with the LAEC's modules 1–374 |
| Position | tower boxes z 439.182–478.116 cm (SIDIS position, front at the EC front plane); gcard shift z −107 cm for PVDIS, like the sPHENIX mother |
| Readout front | not turned: the modules keep their z (front at the EC front, readout downstream) and their set is mirror-symmetric in x, so the front layout holds the same 48 modules (`gemc_tables.py` asserts it). Only the sPHENIX mother turns |
| Mother | `solid_sphenix_emcal_star_0zmother`, air: the union of 8 boxes, two per corner (each a rectangle of whole modules: 2 × 4 along each hole edge), 1 mm around the towers; placed at the first box's centre |
| Clearance | mother boxes to the sector envelopes of `solid_sphenix_emcal`, readout back and front: ≥ 5.42 cm (P2), 14.46 cm (P3), asserted in `gemc_tables.py` |

Not modelled, in addition to the LAEC's list: the 1.5 cm fiber-loop space in front of the tower (the layout puts the
tower front at the EC front plane; the loops would reach 1.5 cm upstream of it, where the SIDIS MRPC back face leaves
2.8 cm) and any holder in the corners. The 13.9 cm readout space behind the tower is empty air.

Files (this folder): `config_star.dat`, `solid_sphenix_emcal_star.pl`, `solid_sphenix_emcal_star_geometry.pl`,
`solid_sphenix_emcal_star_defs.pl`; written by `gemc_tables.py`: `solid_sphenix_emcal_star__parameters_<P>back.txt`
(constants, module centres `mod<k>_x/y`, mother boxes `comp<i>_*`); written by the Perl driver:
`solid_sphenix_emcal_star__{geometry,materials,hit}_<P>back.txt`, `solid_sphenix_emcal_star__bank.txt`.
(`solid_sphenix_emcal_star__parameters_<P>back_nofiber.txt` are leftovers of a first version, not used.)
