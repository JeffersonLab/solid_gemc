```text
Klaus's permanent dipole magnet is made by rings with cad file "../geometry/magnet_cad_11rings/MagnetCubes_21.stl" and ../geometry/magnet_cad_11rings/AnnularPlateHardcoded-AnnularPlate_21.stl"
They are many 1 inch magnet cube and their frame
each ring is about 25mm thick with 150mm diameter inner opening

the calculation of ring_d_14cm_rho_Beff.xlsx shows
the center field about 0.2T
the center field integral 0.005Tm and the avarage field integral 0.0062Tm per ring

map_20251022.C then fit the field point to generate field maps, it use 30mm ring thickness to avoid possible geometry overlap
this increases the field integral by 20% to be 0.006Tm central and 0.00744Tm per ring
(this can be changed once the magnet is built and we have more information)

```

New files (2026-12-08)
- HallC_Permanent_Magnet_Bx_Integral.xlsx: measured on-axis Bx of the Hall C rare-earth magnet (Hall-probe z-scan,
  +-40 cm, 0.2 cm steps, sheet Bx_Integral_X=0) and photos of the magnet box.
- magnet_hallcrareearth2026.dat, map_hallcrareearth2026.C: gemc map from the measured field (see below).
- compare/: measured field vs halbach_11ring_4col_field_map (compare_measured.md, .png, .C; extract_measured.py;
  measured_Bx_vs_z.csv).
- 01_field_map.png: field simulation, |B| in the bore cross-section (dipole along +X, bore circle r=65 mm,
  about 0.25 T inside) and in the y=0 longitudinal slice (plate stack z -240..240 mm).
- 02_field_map_0p06T.png: field simulation, longitudinal |B| with the 0.10 T and 0.06 T (600 G) iso-lines;
  on axis 0.06 T is reached at z about +-290 mm.
- 05_force_diagram.png: simulated net repulsion per plate, 22 plates (index 0-21), bolted to the box:
  adjacent-gap 153 lbf, end plate 235 lbf, worst M4 bolt shear 39 lbf vs ~580 lbf (safety factor 15).
- magnet_toaster_v1.step: one magnet plate (mm): 320 x 320 x 16 mm, central hole diameter 130.0 mm,
  154 holes of diameter 5.0 mm, bolt holes of diameter 7.6 and 12.7 mm.
- toaster magnet assembly.step: the magnet assembly (inch), read with step_assembly_extent.py:
    12 magnet_toaster_v1 plates (16 mm), 12 revised top plates (3.2 mm), 15 aluminum dividers (9.5 mm),
    2 side plates small (6.4 mm, at y) and 2 side plates large (6.4 mm, at x); all plates 320 x 320 mm.
    Central hole diameter 130.0 mm in every plate (magnet plate, top plate, divider).
    Stack along z: divider, then 12 x (magnet plate 16 + top plate 3.2 + divider 9.5) = 28.7 mm pitch.
    Magnet plates span z 9.5..341.1 mm (331.6 mm); side plates span z 0..353.8 mm.
    Outer size x,y,z: 332.7 x 332.7 x 353.8 mm (box of side plates and dividers 1-13).
    Dividers 14 and 15 sit at z -9.5..0 and 353.8..363.3 mm (end plates) but are shifted +240 mm in x in the file;
    with them on the stack axis the length is 372.8 mm.
  The 12-plate assembly is not the 22-plate configuration of the simulation pictures above.
- step_assembly_extent.py: prints part copies, extents (mm) and cylinder radii of a STEP assembly.

magnet_hallcrareearth2026.dat (2026-12-08) is the map from the measured field
(HallC_Permanent_Magnet_Bx_Integral.xlsx, on-axis Hall-probe z-scan, made by map_hallcrareearth2026.C):
Bx(x,y,z) = measured on-axis Bx(z) x f(r)/f(0), with f(r) the calculated transverse fit of map_20251022.C
(the transverse shape is NOT measured). Grid x,y -70..70 mm step 7, z -400..400 mm step 5
(scan frame: z = stepper Z - 57.95 cm; the measured FWHM midpoint is at z=+8.8 mm).
See the note on DISPLACE_FIELDMAP / ROTATE_FIELDMAP below before placing it at 18 deg.
On axis: peak 1935.6 G, integral 0.0683 Tm (halbach_11ring map: 1950.8 G, 0.0644 Tm).
Comparison of measured field and halbach_11ring map: compare/compare_measured.md

General note: DISPLACE_FIELDMAP / ROTATE_FIELDMAP in gemc 2.9 (checked 2026-12-08)
- DISPLACE_FIELDMAP shifts the map origin: the map is looked up at (lab point - displacement).
- ROTATE_FIELDMAP rotates only the field VECTOR read from the map. It does NOT rotate the
  map region or its coordinates: the map is still looked up on lab-aligned x,y,z axes.
  Source: solid_gemc/mod/gemc/2.9/fields/mappedField.cc, GetFieldValue(), where the coordinate
  rotation is commented out ("this rotated only the coordinates but we need to rotate the fields
  not the coordinate"); RotateField() is applied to B in symmetries/cartesian_3d.cc.
- Test in gemc 2.9: magnet_hallcrareearth2026, no displacement, 1 GeV e- along lab z, flux plane at z=150 cm:
    no rotation,         track at x=y=0:     py = -20.542 MeV/c
    ROTATE 90 deg about x, track at x=y=0:   py = -20.542 MeV/c  (rotated region: only ~14 cm of field, ~10 MeV/c)
    ROTATE 90 deg about x, track at y=20 cm: py = 0              (rotated region would give a kick)
  A rotation about x leaves Bx unchanged, so only the region could change the result; it did not.
- Test with the simple box map nps_corrector_Bx (uniform Bx=2043 G, x +-35 mm, y +-70 mm, z 0-210 mm;
  full kick 0.3*0.2043 T*0.21 m = 12.86 MeV/c), 1 GeV e- along lab z, no displacement:
    no rotation, track (0,0):           py = -12.87
    no rotation, track x=5 cm:          0
    ROTATE 90 deg about z, track (0,0): px = -12.87, py = 0   (field turned to By)
    ROTATE 90 deg about z, track x=5 cm: 0        (rotated region x +-70 mm would give 12.86)
    ROTATE 90 deg about z, track y=5 cm: px = -12.87 (rotated region y +-35 mm would give 0)
  With the farm settings of do_it_all.sh_nps15deg (DISPLACE -490,0,1829 cm, ROTATE 0,15deg,0), e- along the 15 deg axis:
    nps_corrector_By: transverse kick 13.31 MeV/c (lab-aligned box, 21.7 cm path: 13.32; rotated box: 12.86)
    nps_corrector_Bx: py = -8.12 MeV/c (lab-aligned box x +-35 mm, track leaves its side after 13.2 cm: 8.09)
  The field vector is rotated in the right sense (B perpendicular to the 15 deg track).
- Consequence: a map placed with DISPLACE+ROTATE on a tilted magnet axis (e.g. farmjob/do_it_all.sh_*rings,
  18 deg) is a lab-aligned box, and tracks along the magnet axis cross only part of it.
  halbach_11ring_4col_field_map with the do_it_all.sh_11rings settings: 1 GeV e- along the 18 deg axis
  gets 15.8 MeV/c instead of 19.3 MeV/c (~22 cm of the 33 cm map crossed).
- For a tilted magnet, make the map on a lab-aligned grid (field vector already rotated) and use
  DISPLACE_FIELDMAP only; or check the result with a single-track test like the one above.
- Fix (2026-12-08, merged into JeffersonLab/solid_gemc master by PR #24, commit c77e89b; mod/gemc/2.9/new.txt item 6): mappedField.cc
  now rotates the lookup point into the map frame with the inverse rotation (RotatePointToMap), so
  B_lab(x) = R * B_map( R^-1 * (x - displacement) ) and the map region turns with the field.
  The same tests after rebuilding (bin/solid-gemc-run build):
    no rotation, track (0,0), magnet_hallcrareearth2026: py = -20.542 (unchanged)
    ROTATE 90 deg about x, track (0,0):                  py = -9.985 (expected 9.97: 14 cm across the field)
    ROTATE 90 deg about x, track y=20 cm:                py = -3.642 (expected 3.63, map z=+20 cm)
    nps_corrector_Bx, ROTATE 90 deg about z, x=5 cm:     px = -12.871 ; y=5 cm: 0
    do_it_all.sh_nps15deg settings: nps_corrector_By 12.86, nps_corrector_Bx 12.86 MeV/c (full 21 cm)
    do_it_all.sh_11rings settings, halbach_11ring, 18 deg track: py = -19.418 (expected 19.40)
  With the fix, magnet_hallcrareearth2026 at the 11-ring CAD magnet centre (FWHM midpoint on it):
    -DISPLACE_FIELDMAP="magnet_hallcrareearth2026, -600.39*cm, 0*cm, 1847.82*cm"
    -ROTATE_FIELDMAP="magnet_hallcrareearth2026, 0*deg, 18*deg, 0*deg"
  The gemc3 code (gemc/src, 2026-12-02) has the same vector-only rotation for ASCII maps.

