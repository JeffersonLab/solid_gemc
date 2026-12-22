# Notes on the PVDIS FOM code in this folder

Code read on 2026-12-21 (latest commit touching the folder then: `172f26a update filename and readme`).
File names below are in this folder. The code itself was not changed.

**Bottom line:** use `fileReducer.cxx` → `analysis_PVDIS_FOM_sim.cxx` (2022/06). Only the per-bin
table it prints is a valid FOM; its 2D error map is wrong. The result rests on a 2016–17 trigger-efficiency
table, and the header `userVar` numbering must match the generator version.

## 1. What is computed

FOM = relative statistical uncertainty on the PVDIS asymmetry, in %, per (x, Q²) bin:

    δA/A = 100 / ( P_b · <A> · sqrt( Σ rate·acc·eff · T ) )

| Symbol | Value / meaning |
|---|---|
| rate | per-event rate weight (Hz) from the eicRate generator; already contains the luminosity (50 µA on 40 cm LD2), so beam current and target length never appear in the code |
| <A> | rate·acc·eff-weighted mean of `-Abeam` (the generator stores Abeam as negative) |
| P_b | 0.85 |
| T | 120 days (11 GeV); 30 days (6.6 GeV) |
| acc | 1 if the primary electron (tid==1) hits the FAEC virtual plane (flux id detector 3 / sub 1 / subsub 1) at 110 < r < 270 cm |
| eff | EC electron trigger efficiency from a (r, p) table at the EC front face |
| cut | W > 2 GeV |

## 2. Files: four generations of the same calculation

| File | Era / author | Input | Status |
|---|---|---|---|
| `pvdis_FOM.C` | old SVN copy (jlabsvn `solid/study/PVDIS_FOM`) | separate generator file (hard-coded path) + old gemc_evio flux format (`Tflux->GetEntry(i+1)` offset bug workaround) | historical; acceptance 110 ≤ r < 250 cm; optional trigger eff from external `TriggerSummary*.root` files that are not in the repo, split by sector half (φ mod 12° < 6°) |
| `analysis_PVDIS_FOM.C` | 2020/04, Zhiwen | new gemc ROOT trees (`header`, `generated`, `flux`) + separate generator file for Abeam, matched by entry index | **does not compile**: `pb`, `time`, `Nbin`, `bin`, `theta`, `hit_phi_FAEC/FASPD/LASPD` are never defined; eff = 1 always; the r cut is commented out (line 429) |
| `analysis_PVDIS_FOM.C_devel` | 2021/02, Weizhi | one sim file, Abeam in `userHeader` (userVar002–005 = x, y, W, Q²; 006 rate; 007 Wprate; 009 Abeam) | one-pass version; `numberOfFile = 100` hard-coded (line 151); flags `Is_Rad`, `Require_GEM`, `Is_badroot` (skips a bad first entry of devel pass1 files) |
| `fileReducer.cxx` + `analysis_PVDIS_FOM_sim.cxx` | 2022/06, Weizhi | sim file → `output_reduced.root` → FOM | **latest; use this** |
| `PVDIS_tri_eff_Rakitha1.h` | 2016–17, Rakitha | — | trigger-efficiency tables, included by the latest pipeline and by `_devel` |

## 3. Latest pipeline in detail

### Step 1 — `fileReducer("…_<N>files_….root")`

- Reads N from the filename (`_<N>files_`) and divides every rate by N to undo the hadd of N files.
  `SplitFiles = true` instead loops over a hard-coded list of 200 files.
- From `userHeader`: userVar012 x, 013 y, 014 W, 015 Q², 006 rate, 007 rateRad, 009 Abeam, 011 Ei.
  From `generated`: the electron's momentum (MeV → GeV) and vertex.
- Keeps an event only if it has exactly one generated particle and a tid==1 hit on the FAEC plane
  with 110 ≤ r ≤ 270 cm. Stores that hit's `ecR` (cm) and `ecP` (GeV).
- Writes tree `T` to `output_reduced.root` in the current folder (fixed name).

### Step 2 — `analysis_PVDIS_FOM_sim("output_reduced.root")`

- Recomputes Q², x, y and W from the **generated electron momentum with a fixed BeamEnergy**
  (11 GeV, or 6.6 GeV if `#define USE11GeV` at line 41 is commented out). The header x and Q²
  are read but overwritten. For eAll, whose radiative effects make the true incoming energy lower
  than the beam's, this gives reconstructed-like kinematics.
- `rate`, or `rateRad` if `Is_Rad = true` (only the eAll generator has internal radiative effects).
- eff = `GetElectronTriggerEffi(GetRadiusIndex(ecR), GetMomentumIndex(ecP))`: 8 r bins of 20 cm
  (110–270 cm) × 35 p bins of 0.2 GeV (1–8 GeV). Outside the table eff = 0, so electrons
  above 8 GeV or below 1 GeV count for nothing. The 9th row (all-radii average) is never used.
- Binning, 11 GeV: 15 bins in x from 0.20 to 0.80, each x bin from 0.35 to 0.67 split in Q² at
  5.8 / 6.4 / 7.0 / 7.6 / 8.2 / 8.8 GeV². 6.6 GeV: 7 x bins, no Q² split.
- Prints `y_ave  Q2_ave  Abeam_ave  rate  AbeamErr(%)` per bin; draws the 2D error map with the
  per-bin values as red markers and text, plus a kHz rate map in (x, Q²). **Writes no file and
  saves no plot.**

## 4. Problems that affect results

1. **The 2D map `AbeamErr_Q2x_acc` is wrong** (`analysis_PVDIS_FOM_sim.cxx:166`, the same bug in all
   older scripts). It sums 1/sqrt(rate_i·T) over the events in a cell, which grows with the number of
   events; the correct value is 1/sqrt(Σ rate_i·T). Only the printed per-bin table, and the red
   numbers drawn from it, are valid. (The older `ApvErr_Q2x_acc_bin`, from summed rates, is correct.)
2. **The trigger-efficiency table is from 2016–17**, made for an older EC and field configuration.
   If the current geometry differs, the FOM inherits that mismatch: this is the biggest physics
   assumption in the result. The header comment mentions sector separation, but the lookup
   functions take no sector argument.
3. **`userVar` numbering differs between versions**: x, y, W, Q² come from 002–005 in `_devel` and
   from 012–015 in `fileReducer`. Using a script with a generator version it wasn't written for
   reads the wrong columns silently. Check a file's `userHeader` before use.
4. **Fragile filename parsing in `fileReducer`**: the readme's example file
   (`…_filenum100_1e6.root`) is rejected because the code needs `_<N>files_`. The first `files_`
   anywhere in the path is used, a directory name included. `for (size_t i=found; i>=0; i--)`
   never stops on `i>=0` (a size_t is never negative), so a name without `_` before `files_` reads
   out of bounds.
5. Minor issues:
   - The 6.6 GeV runtime comment says "120 days" but the code uses 30 (`analysis_PVDIS_FOM_sim.cxx:66`).
   - If an event has several FAEC tid==1 hits, the last one wins.
   - The reducer loop skips the last entry (`entry < N_events-1`).
   - r = 110 cm exactly passes the reducer's cut but gets eff = 0 (the lookup needs r > 110).

## 5. Open items

1. Check that the current PVDIS generator output puts x, y, W, Q² in `userVar012–015`.
2. A corrected script: per-bin FOM only, or a correct 2D map; save the table and plots
   (`.svg`/`.pdf` if run with a ROOT build without PNG support); take N as an argument.
