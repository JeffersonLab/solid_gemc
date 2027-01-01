# STAR FCS ECal (PHENIX PbSc) module: facts for reuse in the SoLID LAEC (Phase 1)

## Sources

In order of authority for geometry.

1. **STAR simulation geometry** `star_ref/star-sw/WcalGeo1.xml` (star-sw `StarVMC/Geometry/FcsmGeo`, A. Ogawa 2018,
   positions updated 2021–22; commit in `star_ref/star-sw/commit.txt`). The comment says it is "based on Phenix fortran
   code emc.f and emc_trk_media.f". It is ported in `layout_study.py` (constants at the top).
2. **PHENIX calorimeter paper**, L. Aphecetche et al., NIM A 499 (2003) 521.
   - Read by **route 1** (ScienceDirect HTML), with figure descriptions by a vision subagent.
   - Text: `star_ref/phenix_nim2003/aphecetche2003_phenix_calorimeter.md`.
   - No PDF backup: the download was refused.
3. **CALOR97 report**, G. David et al., "The PHENIX PbSc calorimeter and its performance" (OSTI 658371, BNL-65312).
   - An 11-page scan without a text layer, read page by page as images.
   - STAR FCS talks: FEE and readout (Aug 2021), radiation damage (Feb 2022), QM2023.
   - All are summarized, with page references, in `star_ref/slides/findings.md` (pdf route).
4. **The user's `rhic_detectors` wiki** (`star_ref/star-fcs.md` and the raw notes). The Ruan 2026 email gives the as-built
   stack.

The ePIC fECal SiPM FDR (`star_ref/slides/fECal_SiPM_FDR.pdf`) is about the **ePIC** W/ScFi calorimeter. Only its
explicit STAR FCS remarks are used.

## Terms

- **tower** = one readout channel.
- **module** = 2 × 2 towers, the mechanical unit.
- **supermodule** = 6 × 6 modules (PHENIX only).
- **half** = one STAR wall of 22 × 34 towers.

## Module and tower

| Quantity | Value | Source / check |
|---|---|---|
| Mechanical unit | **module = 4 optically isolated towers (2 × 2), read out individually** | NIM §2: "Four towers are mechanically grouped together into a single structural entity called a module"; CALOR97 |
| Can a module be split? | No source describes it. Treated as **never split** (decision 6). Each STAR FEE board serves one module: 374 FEE = 374 modules | NIM Fig. 1 (a module is one stack with 4 optical cells); FEE talk p2 |
| PHENIX grouping | 36 modules on a backbone, **welded stainless-steel skins** = supermodule; 18 supermodules in a **steel frame** = sector (2 × 4 m²) | NIM §2.1.1 |
| STAR grouping | single modules re-stacked into 2 halves of 11 × 17 modules. Inferred: 22 × 34 is not a multiple of the 12 × 12 towers of a supermodule, and there is one FEE per module | findings.md (a) |
| Tower face | 5.535 cm (PHENIX); **5.542 cm + 0.03 cm clearance** in the STAR simulation | NIM Table 1; WcalGeo1. The 5.52 cm on the talk and HELIA slides is rounded |
| Pitch used here | tower **5.572 cm**, module **11.144 cm** (outer face 11.114 cm) | WcalGeo1 |
| Sampling stack | 66 cells: 1.5 mm Pb + 4.0 mm scintillator (polystyrene, 1.5 % PT + 0.01 % POPOP); tile edges Al-plated | NIM Table 1, §2.1.1 |
| Stack length | **37.5 cm** "active depth" (PHENIX, cell 0.56 cm). The STAR simulation has **37.734 cm** = 66 × (0.4 + 2 × 0.012 paper) + 65 × 0.15. Same in the Ruan email | NIM Table 1; WcalGeo1 |
| "33 cm" (QM23, HELIA) | **Unexplained.** The same QM23 slide gives 66 cells of 1.5/4 mm, which is already ≥ 36.2 cm | findings.md (b) |
| Depth | 18 X0 (PHENIX); **18.02 X0** recomputed from the STAR stack; X0eff 2.094 cm; 0.85 λ (PHENIX) | NIM Table 1; `layout_study.py` |
| Molière radius | 5.6 cm (Ruan email); used as-is for the containment metric | email |
| WLS fibers | 36 per tower, BCF-99-29a, 1 mm, running the full length and **looped back at the PHENIX "front"** | NIM Table 1, §2.3, Fig. 1 |
| Laser fiber | 2 mm "leaky fiber" in a central hole of each module; a small gap in the towers' optical isolation | NIM §2.1.2 |
| Plates in STAR simulation | 0.1 cm **steel** + 0.5 cm plastic at **both** stack ends | WcalGeo1 (`WFST`, `WBPL`) |
| STAR simulation simplifications | no WLS fibers, no module skin; the scintillator layer is the sensitive volume; Birks 0.013 / 9.6e-6 | WcalGeo1 |

## Ends of the module: real vs STAR simulation

PHENIX Fig. 1 shows the module:
- the WLS fiber loops at the **"Front"** (the beam side in PHENIX);
- a plate-free box at the **"Back"**, carrying the four phototube fixtures and the fiber-bundle ferrules.

STAR turned the modules round. The PHENIX back (now SiPM + light guide + FEE) faces the STAR IP. The loops are at the
back, lit by a blue LED through an enclosure cover (QM23 p23, radiation-damage talk p8).

| End | Real (best available) | STAR simulation (air) |
|---|---|---|
| Fiber-loop end | **about 1–1.5 cm** of loops beyond the stack (estimate from the not-to-scale NIM Fig. 1). STAR adds an LED enclosure behind it, depth not given | 18.37 cm "space at back (fiber loop)" |
| Readout end | plate-free back box **about 3.5–4 cm**, plus PMT-fixture housings **about 3–4 cm** (NIM Fig. 1, estimate). STAR: acrylic light guide glued (DC 3145 RTV) to the fiber bundle; SiPM board glued to the light guide; FEE on pogo pins. **"Depth (SiPM+FEE+cables) less than 5 cm"** (FEE talk p2); unclear whether that includes the light guide and housings | 13.90 cm "space at front (FEEBds)" |
| Whole tower | estimate ≈ 13.9 (readout end, as in STAR) + 38.9 (stack + plates) + 1.5 (loops) ≈ **54 cm** (± several cm) | **71.21 cm** = the ECal depth of the STAR mechanical drawing, 28.035 in (2018 proposal Fig. 4-10, `star_ref/star2018-forward-upgrade-proposal-note.md`) |

So STAR's 71.21 cm is the mechanical box. Its 13.9 cm front space matches the real readout end: back box + housings
about 7–8 cm (NIM Fig. 1) plus light guide + SiPM + FEE < 5 cm. Its 18.37 cm back space holds about 1.5 cm of loops and
STAR's LED enclosure. The loop-end estimate comes from a not-to-scale drawing. **Open: a mechanical drawing
of the PHENIX module** would settle this, for example G. David et al., IEEE TNS 45 (1998) 692 (NIM ref. [4]).

**STAR loop end, from STAR documents** (2026-12-18, `star_ref/slides/loopend/findings_loopend.md`):
- **What is there:** bare WLS fiber loops, with no cap on each module ("SHASHLYK blocks with exposed WLS fiber loops at
  the back", LED talk 2023 p9). The photo of a half's back side before the Al enclosure went on (p3) shows low, flat
  loops, with small LED driver boards mounted on the module backs.
- **Who owns the cover:** the light-tight cover is the **removable back cover of each half's enclosure**. STAR's
  installation steps are "Remove Back Covers. 2. Install LED boards. … 6. Install back covers" (installation talk p4).
  So **the cover and LED boards are not part of a module**.
- **Size:** no STAR source gives the loop height or the cover gap.
  - Scaled from the 2018 proposal side view (Fig. 4-10, ±1 cm), lines sit about 3.4 cm beyond the stack at the loop end
    and about 4.5 cm beyond it at the readout end. These are probably the module's own end hardware.
  - That would make a bare module about 45 cm long (a guess, from a schematic drawing).
- **How the 18.37 cm is defined:** it is just what is left of the 71.21 cm envelope:
  71.21 − 13.90 − 1.20 − 37.73 = 18.38.
- **Consequence:** reused bare, the dead depth in front of the stack is about 2 cm (NIM Fig. 1) to about 4 cm (Fig. 4-10
  + plates). Any LED monitoring that SoLID adds sets its own cover gap; STAR gives no minimum.

## Readout (STAR)

- **SiPMs:** 4 × 3 × 3 mm² per tower, passively combined into one channel.
  - The type differs between sources: S12572-015 (radiation-damage talk) or S12572-025P (FDR).
  - The SiPM board carries a thermistor.
- **FEE:** one 4-channel board per module, connected by pogo pins.
  - Power 180 mW per channel; air cooling through the enclosure.
  - Patch panels on the sides of the detector.
- **Monitoring:** a blue LED at the loop end (STAR). PHENIX used a UV laser through the leaky fiber.

## Performance (PHENIX unless stated)

| Quantity | Value | Source |
|---|---|---|
| Energy resolution | 8.1 %/√E ⊕ 2.1 % (NIM eq. 1); 8.0 %/√E ⊕ 1.5 % (CALOR97) | NIM §2.3; findings.md (f) |
| Corner response loss | 8 %, the main part of the constant term | NIM §2.3 |
| Position resolution | σx = σ0(E) ⊕ Δ sin θ, with σ0 = 1.55 ⊕ 5.7/√E mm and Δ ≈ X0. At the LAEC angles (16–26°) Δ sin θ ≈ 6–9 mm | NIM eqs. (3)–(4) |
| Timing | ≈ 100–120 ps (EM), ≈ 270 ps (π) | NIM §2.4.2 |
| Sampling fraction (GEANT) | e : π : p = 0.19 : 0.27 : 0.31; STAR uses 0.20 | CALOR97; email |
| Light yield | 12,500 photons/GeV, ≈ 1500 p.e./GeV (PMT); STAR SiPM yield not given | NIM §2.2 |
| STAR resolution | ≈ 10 %/√E, a design target, not measured | QM23 |

## Consequences for SoLID

1. **Unit:** a module of 11.114 × 11.114 cm² at a pitch of 11.144 cm. There are 374 in stock.
2. **Length:** about 54 cm real (estimate), or 71.2 cm if STAR's enclosure spaces are kept. The old LAEC envelope is
   50.5 cm, and up to GEM 5 there are 67 cm.
3. **Orientation (decided 2026-12-18): fiber loops upstream** (the native PHENIX orientation).
   - **Default loop end: the PHENIX drawing** (user, 2026-12-18, "for now"): about 1.5 cm of loops plus 0.6 cm of
     plates in front of the absorber (d = 2.1 cm). Variants: 2–4 cm (STAR documents), 18.37 cm (STAR box).
   - The SiPMs and FEE are downstream and face away from the target.
   - Coverage against loop-end depth: `layout.md` section 6.
4. **Steel:** 2 × 1 mm steel plates per tower in the STAR simulation, about 0.19 kg per module if real (4 towers × 2 plates
   × 30.7 cm² × 0.1 cm × 7.85 g/cm³). PHENIX's welded supermodule skins and sector frames are not part of a module. **The steel content of a
   single module is not known.** It matters in the 1.4 T field (forces, field distortion): ask STAR/PHENIX mechanics.
5. **Availability:** HELIA slide 3: "Ideal for LAEC, but reserved for EIC? → for future EIC, not for immediate use
   by EPIC". To be confirmed with STAR.
6. **Radiation:**
   - STAR lost about 30 % of the signal in 20 days for channels near the beam pipe;
   - the suspects are the RTV glue joint and the BCF-99 fibers, which are not radiation hard (radiation-damage talk);
   - the SoLID LAEC dose must be checked (out of scope for the geometry).
