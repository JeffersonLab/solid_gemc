# Measured Bx vs. gemc map: Hall C permanent magnet (11-ring)

2026-12-08. Measured: `../HallC_Permanent_Magnet_Bx_Integral.xlsx`, sheet `Bx_Integral_X=0`
(Hall probe z-scan on the magnet centreline, ±40 cm, 0.2 cm steps, 401 points;
stepper Z_center = 57.95 cm). Map: `../halbach_11ring_4col_field_map.dat`.

**Conclusion:** the map's central field agrees with the measurement to 0.8 %. Its on-axis
∫Bx dz is 5.8 % low, because the map is a hard-edged 33.0 cm box and the real
field has fringe tails.

![comparison](compare_measured.png)

## Numbers (on axis, r = 0)

| Quantity | Measured | Map (`halbach_11ring`) | Map / meas. | readme design (25 mm rings) |
|---|---|---|---|---|
| Central Bx | 1935.6 G (peak, z = +2.2 cm) | 1950.8 G | 1.008 | ≈ 2000 G |
| ∫Bx dz | 0.06834 T m | 0.06438 T m | **0.942** | 0.055 T m (11 × 0.005) |
| L_eff = ∫B dz / B_peak | 35.3 cm | 33.0 cm (box) | 0.935 | 27.5 cm |
| FWHM | 34.8 cm (−16.5 … +18.3 cm) | 33.0 cm | — | — |
| p_T kick, 0.3·∫B dz | 20.5 MeV/c | 19.3 MeV/c | 0.942 | 16.5 MeV/c |

The measured ∫ agrees with the spreadsheet's own `SUMPRODUCT` (68344 G cm).
The design column comes from `../readme.md`. The readme's rounded per-ring value for
30 mm rings (0.006 T m) gives 0.066 T m for 11 rings. The map file itself has 0.0644 T m,
because the fit's r = 0 value is 1950.8 G, not 2000 G.

## Shape

The map box is centred on the midpoint of the measured FWHM (z = +0.88 cm), so the
comparison is about shape, not about the stepper's zero.

- Inside the box (|z − 0.88| < 16.5 cm), the measurement holds 84.2 % of its ∫B dz. The
  remaining **15.8 % sits in the fringe tails** (still about 40–70 G at ±30 cm).
- Inside the box, the map is **12 % too high** (64376 vs 57578 G cm). The real field
  is flat only near the centre: it falls to 89 % of peak at z = −10 cm and to 58 % at
  the box edges.
- The two effects partly cancel, which leaves the 5.8 % net deficit.

## Impact on the simulation

- **Total bend** of an on-axis track is 5.8 % too small. Scaling the map up by about
  1.06 would fix it, e.g. `SCALE_FIELD="halbach_11ring_4col_field_map, 1.06"`.
  - Trade-off: the central field would then sit 7 % above the measurement.
  - The scale also multiplies the off-axis field, which is untested.
- **The box shape does not matter for through-going tracks.** To first order, a track's
  position downstream of the magnet depends only on ∫B dz and on the z-centroid of the
  field. The measured centroid (+0.93 cm) and the box centre (+0.88 cm) agree, so the
  shape adds nothing beyond the 5.8 % and the ~1 cm placement offset below.
- **Where shape does matter:** particles that start or stop inside the fringe region, and
  off-axis tracks. The off-axis case is not testable with this scan.
- A map with the measured z-profile, Bx(r = 0, z) from this scan × the existing
  r-dependence, would fix both the integral and the shape.
- **Placement in the farm job** (`../../farmjob/do_it_all.sh_11rings`): **wrong in gemc 2.9.**
  The job uses `DISPLACE_FIELDMAP -595, 0, 1832 cm` and `ROTATE_FIELDMAP 0, 18°, 0`.
  - `ROTATE_FIELDMAP` rotates only the field vector. The code that would rotate the
    coordinates is commented out in `mod/gemc/2.9/fields/mappedField.cc`.
  - So the map region stays a lab-aligned box (x ±7 cm, z 1832–1865 cm), while the magnet
    lies on the 18° line.
  - A 1 GeV e⁻ along the magnet axis spends only 21.8 cm in the box and gets
    15.8 MeV/c instead of 19.3. gemc gives 15.82; a line-integral model gives 15.81.
  - The original placement note here (map axis on the magnet axis to 0.3 cm, about 1 cm
    upstream) assumed the coordinates are rotated. That assumption is false.
  - `../../analysis/hallc2026.gcard` and `hallc2026_batch.gcard` set `HALL_FIELD` with
    no displacement. Unless `DISPLACE_FIELDMAP`/`ROTATE_FIELDMAP` are passed on the
    command line, the map sits at the target (lab origin) when running from those.

## What this scan cannot test

- **Transverse shape.** The map rises from 1951 G at r = 0 to 3532 G at r = 70 mm and
  assumes Bx depends on r only. A single centreline scan says nothing about it.
- **Sign and orientation.** The probe's sign and orientation relative to the map's +x
  are not recorded. The measured Bx is positive, like the map, but that may be a convention.
- **Ring count and pitch.** The built ring count and pitch are not in the spreadsheet;
  the photos show only the closed box. The comparison assumes the measured magnet is
  the 11-ring configuration.

## Reproduce

```sh
python3 -I extract_measured.py ../HallC_Permanent_Magnet_Bx_Integral.xlsx measured_Bx_vs_z.csv
bash -c 'source /group/halla/apps/ROOT/6.36-08/el9/RelWithDebInfo/bin/thisroot.sh && root -l -b -q compare_measured.C'
```

## Follow-up: measured map (2026-12-08)

`../magnet_hallcrareearth2026.dat`, made by `../map_hallcrareearth2026.C`, implements
option 1: the measured Bx(z) × the calculated f(r)/f(0).
- **z frame:** the scan frame, −400 to 400 mm. The FWHM midpoint is at +8.8 mm.
- **gemc 2.9 check:** a 1 GeV e⁻ on axis, no displacement, flux plane at z = 150 cm.
  - New map: p_y = −20.54 MeV/c, y = −30.6 mm. The expected kick is 20.5 MeV/c.
  - Old map, earlier run: p_y = −19.35 MeV/c. The expected kick is 19.3 MeV/c.
- **Along the 18° magnet axis** with `DISPLACE`+`ROTATE`, both maps are truncated, because
  gemc does not rotate the map region (see above).
  - Old map: 15.8 MeV/c.
  - New map with an axis-shifted origin (−599.83, 0, 1846.86 cm): 23.7 MeV/c. The
    track crosses high-r map cells there.

