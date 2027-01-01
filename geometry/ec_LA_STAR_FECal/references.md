# References for ec_LA_STAR_FECal

Every outside source used for this detector, where to get it, and what was taken from it, so that anyone can check the
numbers. The downloaded copies sit in `star_ref/` (not in git). **Checked** = on 2026-12-31 the file behind the link was
downloaded and is byte-identical to the copy that was used. How each number follows from its source: `module_spec.md`.

## Geometry source: STAR simulation code

Repository https://github.com/star-bnl/star-sw, commit `19ae8f5f3f201f9ef90596c1f1eae7a73b29cb57`, folder
[StarVMC/Geometry/FcsmGeo](https://github.com/star-bnl/star-sw/tree/19ae8f5f3f201f9ef90596c1f1eae7a73b29cb57/StarVMC/Geometry/FcsmGeo).

| File | Taken from it | Link |
|---|---|---|
| [WcalGeo1.xml](https://github.com/star-bnl/star-sw/blob/19ae8f5f3f201f9ef90596c1f1eae7a73b29cb57/StarVMC/Geometry/FcsmGeo/WcalGeo1.xml) | tower size and clearance, layer stack, end plates, materials, space at both ends (primary source) | checked |
| [FcsmConfig.xml](https://github.com/star-bnl/star-sw/blob/19ae8f5f3f201f9ef90596c1f1eae7a73b29cb57/StarVMC/Geometry/FcsmGeo/FcsmConfig.xml) | which geometry version the STAR simulation uses (`WcalGeo1`) | checked |
| [PlatGeo1.xml](https://github.com/star-bnl/star-sw/blob/19ae8f5f3f201f9ef90596c1f1eae7a73b29cb57/StarVMC/Geometry/FcsmGeo/PlatGeo1.xml) | support platform, for context | checked |

## Papers and reports

| Source | Taken from it | Link |
|---|---|---|
| L. Aphecetche et al., "PHENIX calorimeter", NIM A 499 (2003) 521–536 | module unit, tower size, cell, fibers, active depth, resolution | https://doi.org/10.1016/S0168-9002(02)01954-X (subscription; DOI record checked) |
| G. David et al., "The PHENIX PbSc Calorimeter and its Performance", CALOR97, BNL-65312 | module construction, supermodule skins | https://www.osti.gov/servlets/purl/658371 (checked) |
| "The PHENIX lead-scintillator electromagnetic calorimeter: test beam and construction experience", IEEE Trans. Nucl. Sci. 45 (1998) 692–697 | **not read**; the place to look for a dimensioned module drawing | https://doi.org/10.1109/23.682617 (DOI record checked) |
| O. D. Tsai et al., "Development of a forward calorimeter system for the STAR experiment", J. Phys. Conf. Ser. 587 (2015) 012053 | background only: the 2014 prototype, a different design | https://doi.org/10.1088/1742-6596/587/1/012053 (DOI record checked) |
| Zhen Wang for STAR, "STAR forward detector upgrade status and performance", EPJ Web Conf. 296 (2024) 16003 | as-built system: number of towers, acceptance | https://doi.org/10.1051/epjconf/202429616003 (DOI record checked) |
| STAR Collaboration, "The STAR Forward Calorimeter System and Forward Tracking System", proposal, November 2018 | 28.035 in (71.21 cm) ECal depth, Fig. 4-10 | https://drupal.star.bnl.gov/STAR/files/Proposal.ForwardUpgrade.Nov_.2018.Review.pdf (see note) |
| M. Sergeeva et al., "Results of the 2019 STAR FCS Test Beam at FNAL", STAR note | light guide and gluing remarks only | https://drupal.star.bnl.gov/STAR/files/STARNote_0.pdf (see note) |

Note: on 2026-12-31 the STAR site answered "503 service unavailable", so these two links could not be compared. The
copies used came from the Internet Archive on 2026-12-18 (put `https://web.archive.org/web/2024/` in front of the link).

## Talks

| Source | Taken from it | Link |
|---|---|---|
| Zhen Wang, "STAR Forward Detector Upgrade Status and Performance", Quark Matter 2023 | stack numbers, the unexplained "33 cm", LED side | [pdf](https://indico.cern.ch/event/1139644/contributions/5541589/attachments/2709472/4704633/Zhen_QM23_FWD_Upgrade_v4.pdf) (checked) |
| T. Camarda, T. Ljubicic, O. Tsai, G. Visser, "STAR Forward Calorimeter Frontend and Readout, and application at EIC", 23 Aug 2021 | readout: one FEE board per module | [pdf](https://indico.bnl.gov/event/12911/contributions/53743/attachments/36835/60613/STAR_FCS_FEE_and_Readout.pdf) (checked) |
| O. Tsai, "FCS Radiation damages, Summer Shutdown", 14 Feb 2022 | SiPM type, radiation damage, LED side | [pdf](https://indico.bnl.gov/event/14879/contributions/60244/attachments/39847/66189/FCS_ECal_Raddamages.pdf) (checked) |
| O. Tsai, "SiPM in Forward ECal", ePIC final design review, 14 Sep 2023 | only its remarks on the STAR FCS; the rest is about the ePIC calorimeter | [pdf](https://indico.bnl.gov/event/20382/contributions/80144/attachments/49537/84687/fECal_SiPM_FDR.pdf) (checked) |
| O. Tsai, "Examples of functionality of STAR FCS LED monitoring system", ePIC calorimeter meeting, 13 Dec 2023 | fiber-loop end, LED system | [pdf](https://indico.bnl.gov/event/21546/contributions/84500/attachments/51608/88265/ePICCalo_12132023_fcsled.pdf) (checked) |
| "FCS commissioning before and during run", 20 Jan 2021 (file `FCC20210120_akio.pdf`) | marginal: LED box is a control unit | [pdf](https://indico.bnl.gov/event/10319/contributions/45008/attachments/32368/51478/FCC20210120_akio.pdf) (checked) |

STAR forward upgrade meeting, 20–21 July 2020, https://indico.bnl.gov/event/8967/ :

| Source | Taken from it | Link |
|---|---|---|
| O. Tsai, ECal and HCal installation task list | back covers, LED boards, light guides | [pdf](https://indico.bnl.gov/event/8967/contributions/39835/attachments/29512/45916/f2f_oleg_installation.pdf) (checked) |
| O. Tsai, "FCS Production Status" | readout end | [pdf](https://indico.bnl.gov/event/8967/contributions/39829/attachments/29511/45915/f2f_oleg_production.pdf) (checked) |
| G. Visser, "FCS frontend electronics and some related items" | FEE board and standoffs | [pdf](https://indico.bnl.gov/event/8967/contributions/39830/attachments/29514/45919/FCS_FEE_20200721.pdf) (checked) |
| T. Camarda, "Electronics Installation" | LED boards, LED box | [pdf](https://indico.bnl.gov/event/8967/contributions/39831/attachments/29494/45922/Electronics_Installation_rev2.pdf) (checked) |
| "FCS Trigger Status" (file `FCSF2F_Akio_20200720.pdf`) | looked at, nothing used | [pdf](https://indico.bnl.gov/event/8967/contributions/39821/attachments/29468/45829/FCSF2F_Akio_20200720.pdf) (checked) |
| T. Camarda, T. Ljubicic, "Electronics & DAQ Status" | looked at, nothing used | [pdf](https://indico.bnl.gov/event/8967/contributions/39832/attachments/29495/45880/F2F_Mtg_Jul_2020.pdf) (checked) |
| Integration schedule for 2020 and 2021 | looked at, nothing used | [pptx](https://indico.bnl.gov/event/8967/contributions/39834/attachments/29465/45818/Integration_Schedule_for_2020_and_2021.pptx) (checked) |

## Reading notes

Repository https://github.com/zhaozhiwen/rhic_detectors, commit `8e0d73ec001b0c6cb19f0c703aa21b5b4dff5ac6` (all five
checked): [star-fcs](https://github.com/zhaozhiwen/rhic_detectors/blob/8e0d73ec001b0c6cb19f0c703aa21b5b4dff5ac6/wiki/synthesis/star-fcs.md),
and the notes on the
[2018 proposal](https://github.com/zhaozhiwen/rhic_detectors/blob/8e0d73ec001b0c6cb19f0c703aa21b5b4dff5ac6/raw/star2018-forward-upgrade-proposal-note.md),
[Tsai 2015](https://github.com/zhaozhiwen/rhic_detectors/blob/8e0d73ec001b0c6cb19f0c703aa21b5b4dff5ac6/raw/tsai2015-fcs-prototype-note.md),
[Wang 2024](https://github.com/zhaozhiwen/rhic_detectors/blob/8e0d73ec001b0c6cb19f0c703aa21b5b4dff5ac6/raw/wang2024-star-forward-upgrade-note.md) and
[Ruan 2026](https://github.com/zhaozhiwen/rhic_detectors/blob/8e0d73ec001b0c6cb19f0c703aa21b5b4dff5ac6/raw/ruan2026-fcs-specs-email-note.md).

## Sources without a public original

- **L. Ruan, email with the FCS construction specifications, 2026.** Gives the as-built stack. Only the Ruan 2026 note
  above is public. The stack numbers can be checked independently in `WcalGeo1.xml`.
- **X. Zheng, "(Latest) ECal Options for HELIA", 16 Dec 2026.** Idea of reusing the STAR ECal, and the availability
  question. No public link; the copy is `../ec_FA_sPHENIX_EMCal/layout/HELIA_ECal_options_latest.pdf`.
- **STAR construction pages and mechanical drawings** (`www.star.bnl.gov/protected/…`) need a STAR login and were not
  read. They would settle the open points on module length and loop-end depth.
