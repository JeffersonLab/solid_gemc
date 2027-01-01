# References for ec_FA_sPHENIX_EMCal

Every outside source used for this detector, where to get it, and what was taken from it, so that anyone can check the
numbers. The downloaded copies sit in `sphenix_ref/` (not in git). **Checked** = on 2026-12-31 the file behind the link
was downloaded and is byte-identical to the copy that was used. How each number follows from its source:
`module_spec.md`.

## sPHENIX geometry data

Repository https://github.com/sPHENIX-Collaboration/calibrations, commit `2a978b36929a6410debcefc21245568dfd38451a`.

| File | Taken from it | Link |
|---|---|---|
| [cemc_geoparams-0-0-4294967295-1673617702.xml](https://github.com/sPHENIX-Collaboration/calibrations/blob/2a978b36929a6410debcefc21245568dfd38451a/CEMC/Geometry_2023ProjTilted/cemc_geoparams-0-0-4294967295-1673617702.xml) | shape, position and tilt of every block, fiber numbers and sizes, skin, light guides (primary source) | checked |

## sPHENIX simulation code

Repository https://github.com/sPHENIX-Collaboration/coresoftware, commit `4bd192fab44c7d30d96e54c2c8596c074fe67731`,
folder [simulation/g4simulation](https://github.com/sPHENIX-Collaboration/coresoftware/tree/4bd192fab44c7d30d96e54c2c8596c074fe67731/simulation/g4simulation).

| File | Taken from it | Link |
|---|---|---|
| [g4detectors/PHG4FullProjTiltedSpacalDetector.cc](https://github.com/sPHENIX-Collaboration/coresoftware/blob/4bd192fab44c7d30d96e54c2c8596c074fe67731/simulation/g4simulation/g4detectors/PHG4FullProjTiltedSpacalDetector.cc), [.h](https://github.com/sPHENIX-Collaboration/coresoftware/blob/4bd192fab44c7d30d96e54c2c8596c074fe67731/simulation/g4simulation/g4detectors/PHG4FullProjTiltedSpacalDetector.h) | how blocks are placed in a sector and fibers in a block (ported in `sphenix_emcal_geom.py` and the Perl generator) | checked |
| [g4detectors/PHG4CylinderGeom_Spacalv3.cc](https://github.com/sPHENIX-Collaboration/coresoftware/blob/4bd192fab44c7d30d96e54c2c8596c074fe67731/simulation/g4simulation/g4detectors/PHG4CylinderGeom_Spacalv3.cc), [.h](https://github.com/sPHENIX-Collaboration/coresoftware/blob/4bd192fab44c7d30d96e54c2c8596c074fe67731/simulation/g4simulation/g4detectors/PHG4CylinderGeom_Spacalv3.h), [PHG4CylinderGeom_Spacalv1.cc](https://github.com/sPHENIX-Collaboration/coresoftware/blob/4bd192fab44c7d30d96e54c2c8596c074fe67731/simulation/g4simulation/g4detectors/PHG4CylinderGeom_Spacalv1.cc), [.h](https://github.com/sPHENIX-Collaboration/coresoftware/blob/4bd192fab44c7d30d96e54c2c8596c074fe67731/simulation/g4simulation/g4detectors/PHG4CylinderGeom_Spacalv1.h) | meaning of the parameters in the XML file | checked |
| [g4main/PHG4Reco.cc](https://github.com/sPHENIX-Collaboration/coresoftware/blob/4bd192fab44c7d30d96e54c2c8596c074fe67731/simulation/g4simulation/g4main/PHG4Reco.cc) | materials: `Spacal_W_Epoxy`, SS310 | checked |
| [g4detectors/PHG4SpacalDetector.cc](https://github.com/sPHENIX-Collaboration/coresoftware/blob/4bd192fab44c7d30d96e54c2c8596c074fe67731/simulation/g4simulation/g4detectors/PHG4SpacalDetector.cc), [PHG4SpacalSubsystem.cc](https://github.com/sPHENIX-Collaboration/coresoftware/blob/4bd192fab44c7d30d96e54c2c8596c074fe67731/simulation/g4simulation/g4detectors/PHG4SpacalSubsystem.cc), [PHG4FullProjSpacalDetector.cc](https://github.com/sPHENIX-Collaboration/coresoftware/blob/4bd192fab44c7d30d96e54c2c8596c074fe67731/simulation/g4simulation/g4detectors/PHG4FullProjSpacalDetector.cc), [.h](https://github.com/sPHENIX-Collaboration/coresoftware/blob/4bd192fab44c7d30d96e54c2c8596c074fe67731/simulation/g4simulation/g4detectors/PHG4FullProjSpacalDetector.h) | downloaded with the above, for context | checked |
| [macros: common/G4_CEmc_Spacal.C](https://github.com/sPHENIX-Collaboration/macros/blob/ad9143da2c45dc3a055aa816b90fc1aed04d18b9/common/G4_CEmc_Spacal.C) (repository https://github.com/sPHENIX-Collaboration/macros, commit `ad9143da2c45dc3a055aa816b90fc1aed04d18b9`) | shows that the production simulation loads the XML file above | checked |

## Design report

| Source | Taken from it | Link |
|---|---|---|
| sPHENIX Collaboration, "sPHENIX Technical Design Report", 13 May 2019, Chapter 3 (PDF pages 69–88) | definition of a sector, steel box, light guides, readout space; cross-check of block size, fibers and X0 | [pdf](https://indico.bnl.gov/event/7081/attachments/25527/38284/sphenix_tdr_20190513.pdf), 173 MB (first 1 MB compared, identical) |

## STAR modules in the hole corners of P2 and P3

Tower and materials are those of `../ec_LA_STAR_FECal`; sources in
[its references.md](../ec_LA_STAR_FECal/references.md).

## Software in the 3D page

| Source | Used for | Link |
|---|---|---|
| model-viewer 4.0.0, Google, BSD-3-Clause | the viewer inside `3D/layout_pvdis_3d.html` | https://github.com/google/model-viewer ; [file](https://ajax.googleapis.com/ajax/libs/model-viewer/4.0.0/model-viewer.min.js) |

## Sources without a public original

- **X. Zheng, "(Latest) ECal Options for HELIA", 16 Dec 2026.** Layout idea (slides 6 and 9). No public link; the copy
  is `layout/HELIA_ECal_options_latest.pdf`.
