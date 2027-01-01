# sPHENIX EMCal block, light guide and sector: facts for reuse (Phase 1)

Sources, in order of authority for geometry:
1. **Production simulation geometry:** `sphenix_ref/cemc_geoparams-0-0-4294967295-1673617702.xml` (calibrations
   `CEMC/Geometry_2023ProjTilted`, commit 2a978b3). Loaded by `macros/common/G4_CEmc_Spacal.C` (macros commit in
   `sphenix_ref/macros_commit.txt`).
2. **Detector code:** `PHG4FullProjTiltedSpacalDetector.cc`, `PHG4CylinderGeom_Spacalv1/v3` (coresoftware 4bd192f),
   ported in `sphenix_emcal_geom.py`. Output: `module/sphenix_sector_pair_blocks.csv` (one row per block of one sector pair, 192 blocks, cm).
3. **TDR (2019) Chapter 3:** `sphenix_ref/tdr_emcal.md` (route 3, checked against `tdr_emcal_p69-88.txt`). This is a
   design document, used as a cross-check.
4. **HELIA slides:** `layout/HELIA_ECal_options_latest.pdf`.

**Terms (2026-12-18).** We use the TDR wording, because that is the mechanical unit:
- **sector** = 96 blocks (24 η × 4 φ), one z half; built and installed as one unit in its own stainless box (TDR 3.2.3); 64 in total.
- **sector pair** = the two sectors at the same φ, joined at η = 0 (z = 0). The sPHENIX Geant4 code and XML call this a "sector" (`azimuthal_n_sec` = 32).
- **block** = one absorber block (module), 2 × 2 towers. The Geant4 code calls a block a "tower"; a TDR tower is one light guide, 1/4 block.

Regenerate: `python3 -I sphenix_emcal_geom.py sphenix_ref/cemc_geoparams-0-0-4294967295-1673617702.xml module/`

## Block (= module, 2 × 2 towers)

| Quantity | Value | Source / check |
|---|---|---|
| Blocks | 6144 = 64 sectors × 96 (24 η × 4 φ); 32 in φ × 2 in z | XML; TDR 3.2.1, 3.2.3 |
| Shape | G4Trap, tapered in both directions (2D projective) | XML |
| Narrow face (light-guide end) | 4.571 × 5.051 cm (azimuthal × polar), same for all 24 η positions | XML; TDR drawing: 47.8/46.1 × 50.5 mm |
| Wide face | 5.07–5.26 × 5.05–5.78 cm, depends on η | XML; TDR drawing (block 22): 53.0/51.1 × 54.4 mm |
| Length (absorber) | 12.98–14.71 cm, depends on η (14.04 at η ≈ 0) | XML; TDR Table 3.2: 144 mm; block 22 drawing: 141.5 mm |
| Skin | 0.05 cm | XML `ModuleSkinThickness` |
| Polar tilt (from radial) | 0 for η rows 1–3, then 1.5° → 46.5° at row 24 | XML `pRotationAngleX`; table in `sphenix_emcal_geom.py` output |
| Azimuthal tilt | blocks of a sector fanned by 2.81° each, at −13.2, −10.4, −7.6, −4.8°, mean −9° | XML `azimuthal_tilt`, code port |
| Fibers | 92 × 58 / 2 = **2668** per block, triangular lattice | XML `NFiberX/Y`; TDR 3.2.2 (2668); slides (2668) |
| Fiber | core polystyrene Ø 0.044 cm, PMMA cladding 0.0015 cm, outer r 0.0235 cm; BCF-12 | XML; TDR Table 3.1 |
| Fiber area fraction | ≈ 0.186 of the block cross-section | 2668 · π · 0.0235² / mean cross-section 24.8 cm² |
| Absorber | `Spacal_W_Epoxy`: 12.18 g/cm³, W 0.969, C 0.029, H 0.002 (mass) | PHG4Reco.cc (as in `prototype/spacal_proto3`) |
| Block material, homogenized (layout depth estimates only; GEMC uses real fibers) | **10.11 g/cm³**, W 0.9503, C 0.0463, H 0.0035 (mass) | 0.814 · absorber + 0.186 · fiber (polystyrene, 1.05 g/cm³) |
| X0, homogenized | **0.698 cm** (7.06 g/cm²) | computed from the mass fractions above; TDR: X0 ≈ 7 mm, density 9–10 g/cm³ |
| Molière radius, sampling fraction | ≈ 2.3 cm, ≈ 2.3 % | TDR 3.2.1, Table 3.2 |
| Depth along the axis | 18.6–21.1 X0 | length / X0; TDR: average 20.1 X0, ≥ 18 X0 from the vertex |

## Light guide and readout

| Quantity | Value | Source |
|---|---|---|
| Light guides | 4 per block (one per tower), on the **narrow** (−pDz) face | code: `Construct_LightGuide` displaces the LG by −pDz − LG/2 |
| Size | height 2.54 cm, outer face = 0.5245 × block-face quarter; PMMA (UV acrylic) | XML; TDR Fig. 3.13: 25.4 mm, 24.8 × 22.6 → 12.7 × 12.7 mm |
| SiPM | 4 × Hamamatsu S12572-015P (3 × 3 mm²) per tower, passively summed: 1 channel per tower | TDR 3.2.5; slides |
| Channels | 4 per block | |
| **Which end faces the sPHENIX IP** | **the light-guide / SiPM end** (narrow face at the inner radius) | code (local +z → outward radial for `RotateX(−90°)`); TDR 3.2.4: "read out from the front at the inner radius" |
| Support | wide end (back) glued to an Al sawtooth on a strong-back plate on rails (outer radius) | TDR 3.2.4, Fig. 3.11; slide p6 |
| Material in front of the absorber (sPHENIX) | LG 2.54 cm PMMA ≈ 0.075 X0; light collection + electronics modelled as 1.5 cm teflon ≈ 0.1 X0 total ("10% X0 estimated") | `G4_CEmc_Spacal.C`; TDR Fig. 3.12: 75 mm for LG + electronics + cables |

So **readout `front` (orientation A: SiPM end facing the SoLID target) is the native sPHENIX orientation**: the narrow face and the
light guides face the target, and the block taper opens downstream as in sPHENIX. Readout `back` (the default since 2026-12-18) puts
the sawtooth side (Al support, strong back) upstream. Its thickness is not in the TDR, so it is not quantified.

## Sector and the cut pieces

- One sector = 24 η rows × 4 φ blocks = 96 blocks. Block centres reach z = 142 cm; the vertex extent is 0.3–149.2 cm.
- Azimuthal width at the light-guide face 18.5 cm, at the back face 21.3 cm. Slides say "16–22 cm"; TDR chords are 177/192/228 mm at R 900/975/1156 mm.
- Pieces from cutting a sector every 4 η rows (slide p6). Vertex z extent and polar tilt range:

| Piece | z extent (cm) | length (cm) | tilt (deg) |
|---|---|---|---|
| 1 | 0.3–21.3 | 21.0 | 0.0–1.5 |
| 2 | 20.7–44.4 | 23.7 | 4.6–13.3 |
| 3 | 41.6–68.0 | 26.4 | 16.0–23.7 |
| 4 | 63.6–92.8 | 29.2 | 26.1–32.7 |
| 5 | 87.5–119.7 | 32.2 | 34.7–40.2 |
| 6 | 113.7–149.2 | 35.5 | 41.9–46.5 |

Consecutive pieces overlap in z because the blocks are tilted (sawtooth). The combinations match the slides' numbers:

| Slide (p7) | Combination | Computed |
|---|---|---|
| 46 cm | pieces 1–2 | 44.1 cm |
| 52 cm | 3–4 | 51.3 cm |
| 56 cm | 4–5 | 56.1 cm |
| 118 cm | 1–5 | 119.4 cm |
| 136 cm | "321123", both halves | 2 × 68 cm |
| 150 cm | 1–6 | 148.9 cm |

- Stock: 32 pieces of each type for each sector side (z > 0 and z < 0, mirror images), so 64 per type and 384 in total. The slides also give part of the stock to other uses (LAEC); this study does not subtract that.

## Sector box: slide 6 against the sPHENIX simulation

Decision 13: each sector is reused in its own box, as it is. Slide 6 (EMCal Sector 0 mechanics, 2018) shows the real sector:

![slide 6](module/figs/slide_p6_sector_box.png)

Only the three lengths (67.5", 59.5", 53.5") are printed on the slide, each with "~". Measured on the slide rendered at 300 dpi, the three brackets give 35.7, 35.1 and 35.8 px per inch, so they are drawn to one scale (within 2 %). The box bracket starts 0.6" left of the blocks bracket and ends 8.4" (21 cm) right of it, at the piece-6 end. The source is "EMCal Sector 0 Mechanics", July 2018: the first sector, not necessarily the production drawing. Entries marked "by eye" are not measured.

| Quantity | Slide 6 / TDR (real sector) | sPHENIX simulation (config 5) | Match? |
|---|---|---|---|
| Box length along z | **67.5" = 171.5 cm** (slide; the bracket is to scale, see below) | end walls at z = 0.06 and 149.41 cm: box **149.4 cm** | **no**: 22 cm short |
| Blocks + sawtooth length | 59.5" = 151.1 cm | blocks 0.29–149.18 cm = 148.9 cm (no sawtooth) | yes, within 2 cm |
| Box beyond the blocks | 67.5" − 59.5" ≈ 20 cm in total; by eye all of it at the high-η end (cable and cooling exit, connectors, handle) and the box flush with the blocks at η = 0 | 0.27 cm at both ends | **no** |
| Electronics / cooling | 53.5" = 135.9 cm long, preamp boards, Cu cooling pipes, inside the box | not in the box; a 1.5 cm Teflon cylinder (`CEMC_ELECTRONICS`) | no (approximated outside) |
| Depth (radial) | 25.6 cm: LG + electronics 7.5, W/SciFi 14.4, rails 3.7 (TDR Fig. 3.12); whether the rails are inside the sheet-metal box is not shown; slide side view similar by eye | enclosure R 93.5–113.3 cm: **19.8 cm** (LG + blocks only) | **no**: 5.8 cm thinner |
| Width (φ) | 17.7 cm at the inner face, 19.2 at the W/SciFi inner face, 22.8 at the outer face (TDR Fig. 3.12, symmetric 11.25° wedge) | 18.4 cm inner, 22.4 cm outer; the wedge is **tilted 9°** with the blocks, so its full horizontal extent is 23.5 cm | widths yes; tilt not shown in the TDR. **Tilted 9° with the blocks, as in the simulation code** (user, 2026-12-19) |
| Walls | "sheetmetal box", "thin walled stainless steel" (TDR 3.2.3); thickness not given | SS310, 0.0762 cm (0.03"), side walls on both φ faces, end walls at both ends | thickness unverified |
| Support inside | blocks epoxied (DP460, ~0.5 mm) to an Al sawtooth on a strong back; rails | none; a 0.5 cm SS310 cylinder (`CEMC_SPT`) outside | no (approximated outside) |
| Weight | 326 kg per sector (slide, TDR) | not checked | — |

Conclusions:
- The simulation box is a tight shell around the blocks and light guides. The real box is 22 cm longer (all at the high-η end) and 5.8 cm deeper, and holds the electronics, cooling and sawtooth.
- For the layout, the footprint is what counts: **171.5 cm long** (real), and about **22.8–23.5 cm wide** (TDR, or the simulation's tilted wedge). The layouts without the box stacked the bars at a 21.8 cm pitch (block back face 21.3 cm + 0.5 cm gap); with the real box the pitch is 23.3 cm (`layout_pvdis.md`).
- Box tilt: the real box is taken as tilted 9° with the blocks, as the sPHENIX simulation enclosure is (`PHG4FullProjTiltedSpacalDetector.cc`: G4Trap with pTheta = centre tilt, side walls at −14.6° and −3.4°; XML `azimuthal_tilt` = −9.000°). Decided by the user 2026-12-19: follow the simulation code. An untilted box would have to be about 3 cm wider (19.8 cm × tan 9°) to hold the leaning blocks.
- Not known from slides or TDR: the exact wall thickness, whether the 3.7 cm rail layer is inside the box, and what sticks out past the 67.5" (by eye the connector rack and handle reach a little further).

## Checks done

- **Port of the sector assembly.** On one native sector pair, the SAT separation between all 514 neighbouring block pairs is ≥ 0.038 cm (= 2 × `assembly_spacing` 0.019 cm), with no overlaps. Light-guide frusta are ≥ 0.034 cm from neighbours. See `module/validate_native_sector_pair.md`.
- **Ray trace from the sPHENIX IP.** Median 19.7 X0 (TDR: 20.1 X0 average); 1 % of rays below 11.9 X0, 0.16 % below 10 X0. See `module/validate_native_sector_pair.png`.
- **Slide numbers.** Fibers per block (2668), piece lengths (table above) and sector width all match.

## TDR inconsistencies noted (see `sphenix_ref/tdr_emcal.md`)

24,596 vs 24576 towers; 11.2° vs 11.25° per sector; absorber length 144 vs 141.5 mm. This geometry follows the XML.
