# LAEC layout summary (made by layout_study.py)

- Tower 5.542 cm + 0.03 cm clearance (pitch 5.572); module pitch 11.144 cm; stack 37.734 cm = 18.02 X0 (X0eff 2.094 cm).
- Fibre-loop end upstream; front z = -62.818 cm. Tower length 54.3 cm (PHENIX drawing) or 71.2 cm (STAR box).
- Envelope: module inner edge R >= 70.0 (guidance), outer corner R <= 141.0 (cryostat 144.0).
- Tracks: straight, from the target centre, uniform in area over R 70-137 at z = -62.818 (100k).

| layout | loop end | target | modules | rows | R inner-outer | theta min/med/max | miss | miss R 80-127 | < 10 X0 | < 16 X0 | contained 1 R_M | modules at R<99 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| L1 | loop end ~1.5 cm (PHENIX drawing) | SIDIS He3 | 308 | 24 | 70.6-141.0 | 13.7/20.7/25.5 | 7.7 % | 0.0 % | 25.2 % | 36.0 % | 61.4 % | 133 |
| L1 | loop end ~1.5 cm (PHENIX drawing) | J/psi LH2 | 308 | 24 | 70.6-141.0 | 15.5/23.3/28.5 | 7.7 % | 0.0 % | 26.4 % | 38.2 % | 60.7 % | 133 |
| L1 | loop end 18.37 cm (STAR box) | SIDIS He3 | 308 | 24 | 70.6-141.0 | 13.7/20.7/25.5 | 20.7 % | 4.7 % | 34.4 % | 43.0 % | 54.8 % | 133 |
| L1 | loop end 18.37 cm (STAR box) | J/psi LH2 | 308 | 24 | 70.6-141.0 | 15.5/23.3/28.5 | 22.6 % | 6.4 % | 37.2 % | 45.9 % | 53.5 % | 133 |
| L2 | loop end ~1.5 cm (PHENIX drawing) | SIDIS He3 | 326 | 25 | 70.1-140.9 | 13.7/20.7/25.5 | 5.1 % | 0.0 % | 21.0 % | 31.4 % | 66.3 % | 146 |
| L2 | loop end ~1.5 cm (PHENIX drawing) | J/psi LH2 | 326 | 25 | 70.1-140.9 | 15.5/23.3/28.5 | 5.2 % | 0.0 % | 22.7 % | 33.6 % | 65.7 % | 146 |
| L2 | loop end 18.37 cm (STAR box) | SIDIS He3 | 326 | 25 | 70.1-140.9 | 13.7/20.7/25.5 | 18.4 % | 2.7 % | 32.0 % | 39.7 % | 59.3 % | 146 |
| L2 | loop end 18.37 cm (STAR box) | J/psi LH2 | 326 | 25 | 70.1-140.9 | 15.5/23.3/28.5 | 20.4 % | 4.0 % | 35.2 % | 43.1 % | 57.8 % | 146 |
| ideal annulus 70-141 | loop end ~1.5 cm (PHENIX drawing) | SIDIS He3 | 0 | 0 | 70.0-141.0 | 13.7/20.7/25.5 | 0.0 % | 0.0 % | 11.0 % | 19.8 % | 83.1 % | 0 |
| ideal annulus 70-141 | loop end 18.37 cm (STAR box) | SIDIS He3 | 0 | 0 | 70.0-141.0 | 13.7/20.7/25.5 | 9.3 % | 0.0 % | 23.5 % | 31.3 % | 72.7 % | 0 |
| old LAEC (83-137) | - | SIDIS He3 | 0 | 0 | 83.0-137.0 | 13.7/20.7/25.5 | 5.4 % | 0.0 % | 29.4 % | 43.2 % | 59.9 % | 0 |

## Dead depth in front of the stack (SIDIS He3)

| d (cm) | L2 miss | L2 < 16 X0 | L2 contained | ideal miss | ideal < 16 X0 |
|---|---|---|---|---|---|
| 0.00 | 3.9 % | 30.5 % | 67.3 % | 0.0 % | 18.3 % |
| 2.10 | 5.1 % | 31.4 % | 66.3 % | 0.0 % | 19.8 % |
| 5.00 | 7.1 % | 32.7 % | 65.0 % | 0.0 % | 21.8 % |
| 10.00 | 11.3 % | 35.2 % | 62.9 % | 1.6 % | 25.4 % |
| 14.50 | 14.9 % | 37.5 % | 61.0 % | 5.6 % | 28.4 % |
| 18.97 | 18.4 % | 39.7 % | 59.3 % | 9.3 % | 31.3 % |

## L2 row offset (SIDIS He3)

| row offset y0 | symmetric | modules | loop PHENIX: miss | < 16 X0 | contained | STAR box: miss | < 16 X0 |
|---|---|---|---|---|---|---|---|
| 0.00 | yes (baseline) | 326 | 5.1 % | 31.4 % | 66.3 % | 18.4 % | 39.7 % |
| 5.57 | yes | 322 | 5.0 % | 32.4 % | 65.3 % | 18.5 % | 40.3 % |
| 8.60 | no (scan optimum) | 327 | 4.5 % | 31.4 % | 66.6 % | 18.0 % | 39.6 % |

GEM 5 front z = 4.20 cm (R < 99.0): tower back at z = -8.48 (PHENIX drawing) / 8.39 (STAR box).

Layouts:

- L1: grid offset x0=0.00, y0=3.60 cm; 308 modules (1232 towers) of 374
- L2: rows mirror-symmetric about y=0 (a row centred on y=0), runs centred; 326 modules (1304 towers) of 374
