# ec_LA_STAR_FECal

SoLID large-angle EC (LAEC) built from the STAR Forward Calorimeter System ECal (FCS ECal). These are
refurbished PHENIX PbSc shashlik modules, 1496 towers. It replaces the large-angle EC of
`../ec_segmented_moved` (identical in `../ec_segmented_separated`). The sister project for the forward-angle EC is
`../ec_FA_sPHENIX_EMCal`.

Work in progress: see `PLAN.md` for the plan and decisions, and `log.md` for the history (newest first).

## Structure

| Path | What goes there |
|---|---|
| `readme.md` | this file: structure, naming, how to regenerate |
| `PLAN.md` | plan, decisions, gates; update when a decision changes (local, not in git) |
| `log.md` | dated work log, newest entry first (local, not in git) |
| `module_spec.md` | STAR FCS ECal / PHENIX PbSc module facts with sources (Phase 1) |
| `references.md` | every outside source, with its link and what was taken from it |
| `layout.md` | LAEC layout study (L1 grid, L2 rows), pictures inline (Phase 2, Gate 1) |
| `simulation.md` | how the detector is built in GEMC: tower, volumes and copies, ids, hits, bank, what is not simulated (Phase 3) |
| `simulation_figs/`, `simulation_figs.py` | figures for `simulation.md`, made by the script from the L2 parameters |
| `theta_coverage.py` | theta coverage and depth for straight tracks from a vertex (`simulation.md` §8) |
| `layout/` | layout tables (`<layout>_modules.csv`), `summary.md` and `figs/`, made by `layout_study.py` / `layout_figs.py` |
| `*.py` | host-Python tools (layout study, figures); scripts only, outputs go elsewhere |
| `star_ref/` | downloaded inputs: source notes, papers, talks; gitignored, not redistributed |
| `config.dat`, `solid_star_fecal*.pl` | GEMC detector `solid_star_fecal` (Phase 3): driver, geometry, materials, hit, bank |
| `gemc_tables.py` | writes `solid_star_fecal__parameters_<variation>.txt` (dimensions, module centres) |
| `solid_star_fecal__*_<variation>.txt`, `solid_star_fecal__bank.txt` | GEMC tables made by the perl driver; variations `module` (1 module), `block3x3` (9 modules), `L2` (326 modules, baseline), `L1` (308 modules, grid) |
| `ec_la_star_vp__geometry_Original.txt`                              | virtual plane before the EC (detector `ec_la_star_vp`, variation `Original`; written by hand): vacuum ring R 60–143 cm at z = −62.9 cm, 0.08 cm before the EC front; flux bank, id 1. It gives the true track at the EC. The GCard needs `INTEGRATEDRAW` flux. The FAEC plane has id 1 too: with both in one GCard, tell them apart by z |

Simulation runs go in `study/ec_la_star/` of the workspace, never here.

## CSV files

| File | One row is | Columns (cm) | Written by | Read by |
|---|---|---|---|---|
| `layout/L1_modules.csv`, `layout/L2_modules.csv` | one module of the layout (L1 308, L2 326) | `module` (from 0; the module number in the hit id is this + 1), centre `x_cm y_cm`, distance from the beam axis of the centre, the nearest and the farthest point (`r_centre_cm`, `r_inner_edge_cm`, `r_outer_corner_cm`) | `layout_study.py` | `gemc_tables.py` (`x_cm`, `y_cm`), `epi_ptheta_page.py` (study folder) |

## Naming

- GEMC detector name: `solid_star_fecal` (2026-12-19; was planned as `solid_SIDIS_ec_LA_STAR`), distinct from the
  upstream `solid_SIDIS_ec_largeangle`. Bank, sensitivity and hit process are all `solid_star_fecal` (bank id 350;
  hit process `source/2.9/hitprocess/solid_star_fecal_hitprocess.cc`). Hit id = 1000 × module + 10 × tower.
- Terms:
  - **tower** = one readout channel, 5.542 × 5.542 cm (STAR/PHENIX wording);
  - **module** = the mechanical unit of 2 × 2 towers (PHENIX wording);
  - **half** = one STAR North/South wall of 22 × 34 towers.

## Regenerate inputs

    # source notes from the user's literature wiki, pinned commit
    C=$(cat star_ref/rhic_detectors_commit.txt)
    for f in wiki/synthesis/star-fcs.md raw/ruan2026-fcs-specs-email-note.md raw/star2018-forward-upgrade-proposal-note.md \
             raw/tsai2015-fcs-prototype-note.md raw/wang2024-star-forward-upgrade-note.md; do
      gh api "repos/zhaozhiwen/rhic_detectors/contents/$f?ref=$C" --jq .content | base64 -d > star_ref/$(basename $f)
    done

    # STAR simulation geometry of the FCS ECal (primary geometry source), pinned commit
    C2=$(cat star_ref/star-sw/commit.txt)
    for f in WcalGeo1.xml FcsmConfig.xml PlatGeo1.xml; do
      curl -sL -o star_ref/star-sw/$f https://raw.githubusercontent.com/star-bnl/star-sw/$C2/StarVMC/Geometry/FcsmGeo/$f
    done

    # PHENIX calorimeter paper (NIM A499 (2003) 521): HTML read in a browser (route 1); figures from the Elsevier CDN
    for i in $(seq 1 17); do for e in jpg gif; do
      curl -sfL -A "Mozilla/5.0" -o star_ref/phenix_nim2003/figs/gr$i.$e \
        https://ars.els-cdn.com/content/image/1-s2.0-S016890020201954X-gr$i.$e && break; done; done
    # slides and the CALOR97 scan (star_ref/slides/, see findings.md there)
    #   https://www.osti.gov/servlets/purl/658371                                    (CALOR97, G. David et al.)
    #   https://indico.cern.ch/event/1139644/contributions/5541589/attachments/2709472/4704633/Zhen_QM23_FWD_Upgrade_v4.pdf
    #   https://indico.bnl.gov/event/20382/contributions/80144/attachments/49537/84687/fECal_SiPM_FDR.pdf  (ePIC, not STAR)
    #   STAR FCS FEE/readout talk (indico.bnl.gov/event/12911) and radiation-damage talk (indico.bnl.gov/event/14879)

## Regenerate derived files (host python3 with numpy, scipy, matplotlib)

    python3 -I layout_study.py layout        # layout/L1_modules.csv, L2_modules.csv, summary.md (about 1 min)
    python3 -I layout_figs.py layout/figs    # figures for layout.md (about 1 min)

## Regenerate the GEMC tables

    # host python: parameters (dimensions, module centres) per variation
    for v in module block3x3 L2 L1; do python3 -I gemc_tables.py $v; done
    # in the solid_gemc container, from the workspace root (seconds):
    bin/solid-gemc-run exec "cd solid_gemc/geometry/ec_LA_STAR_FECal && ./solid_star_fecal.pl module && ./solid_star_fecal.pl block3x3 && ./solid_star_fecal.pl L2 && ./solid_star_fecal.pl L1"
    # (the container shell is tcsh: no bash for-loops inside exec)
    # the hit process needs a rebuild after a change: bin/solid-gemc-run build
