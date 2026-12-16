// Build magnet_hallcrareearth2026.dat: gemc cartesian_3D map of the Hall C
// rare-earth permanent magnet from the measured on-axis Hall-probe scan.
//
//   Bx(x,y,z) = Bmeas(z) * f(r)/f(0),  r = sqrt(x^2+y^2),  By = Bz = 0
//
// Bmeas(z): compare/measured_Bx_vs_z.csv (from HallC_Permanent_Magnet_Bx_Integral.xlsx,
//           made by compare/extract_measured.py), linearly interpolated.
// f(r):     the transverse fit of map_20251022.C (calculation, not measured;
//           fit range 0-70 mm, the map corners at r=99 mm are extrapolated).
// z frame:  the scan frame, z = stepper Z - Z_center (57.95 cm), -400..400 mm.
//           The FWHM midpoint of the measured profile is at z = +8.8 mm.
//           Map frame = magnet frame (z along the magnet axis). Place it with
//           DISPLACE_FIELDMAP + ROTATE_FIELDMAP; this needs the mod/gemc/2.9 fix that rotates
//           the map region (mod/gemc/2.9/new.txt item 6). Unfixed gemc rotates only the field vector.
//           FWHM midpoint on the 11-ring CAD magnet centre (cc_pro_tcd 18deg, local z -149 cm):
//           -DISPLACE_FIELDMAP="magnet_hallcrareearth2026, -600.39*cm, 0*cm, 1847.82*cm"
//           -ROTATE_FIELDMAP="magnet_hallcrareearth2026, 0*deg, 18*deg, 0*deg"
//
// run: root -l -b -q map_hallcrareearth2026.C
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>

void map_hallcrareearth2026(const char *meas = "compare/measured_Bx_vs_z.csv",
                            const char *out  = "magnet_hallcrareearth2026.dat")
{
  std::vector<double> z, b;  // cm, G
  std::ifstream fm(meas);
  std::string line;
  while (std::getline(fm, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream s(line);
    double sx, sz, zz, bb;
    if (s >> sx >> sz >> zz >> bb) { z.push_back(zz); b.push_back(bb); }
  }
  const int n = z.size();

  // FWHM midpoint of the measured profile
  double Bmax = 0;
  for (double v : b) Bmax = std::max(Bmax, v);
  double zl = 0, zr = 0, h = Bmax / 2;
  for (int i = 1; i < n; i++) {
    if (b[i - 1] < h && b[i] >= h) zl = z[i - 1] + (h - b[i - 1]) / (b[i] - b[i - 1]) * (z[i] - z[i - 1]);
    if (b[i - 1] >= h && b[i] < h) zr = z[i - 1] + (h - b[i - 1]) / (b[i] - b[i - 1]) * (z[i] - z[i - 1]);
  }
  const double zc = 0.5 * (zl + zr);  // cm, scan frame

  auto Bz = [&](double zmap_mm) {  // measured B at map z (mm), scan frame
    double zs = zmap_mm / 10.;
    if (zs < z.front() - 0.1 || zs > z.back() + 0.1) return 0.;
    if (zs <= z.front()) return b.front();  // ends of the scan are at -40.008 / +39.987 cm
    if (zs >= z.back()) return b.back();
    for (int i = 1; i < n; i++)
      if (z[i] >= zs) return b[i - 1] + (b[i] - b[i - 1]) * (zs - z[i - 1]) / (z[i] - z[i - 1]);
    return 0.;
  };
  TF1 f("f", "4.2659e-3 * pow(x,3) - 2.8327e-2 * pow(x,2) + 3.6691 * x + 1950.7985", 0, 100);
  const double f0 = f.Eval(0);

  // grid: x,y as the old map; z every 5 mm over the measured range
  const double xmin = -70, dx = 7, zmin = -400, dz = 5;
  const int nx = 21, nz = 161;  // z -400 .. 400 mm
  if (zmin / 10. < z.front() - 0.1 || (zmin + (nz - 1) * dz) / 10. > z.back() + 0.1) {
    printf("z grid outside the measured range\n"); return;
  }

  std::ofstream o(out, std::ios::trunc);
  o << "<mfield>\n"
    << "  <description name=\"magnet_hallcrareearth2026\" factory=\"ASCII\" comment=\"Hall C rare-earth permanent magnet 2026: measured on-axis Bx(z) x calculated transverse shape, see map_hallcrareearth2026.C\"/>\n"
    << "       <symmetry type=\"cartesian_3D\" format=\"map\" integration=\"ClassicalRK4\" minStep=\"0.01*mm\"/>\n"
    << "       <map>\n"
    << "               <coordinate>\n"
    << "                       <first  name=\"X\" npoints=\"" << nx << "\" min=\"" << xmin << "\" max=\"" << -xmin << "\" units=\"mm\"/>\n"
    << "                       <second name=\"Y\" npoints=\"" << nx << "\" min=\"" << xmin << "\" max=\"" << -xmin << "\" units=\"mm\"/>\n"
    << "                       <third name=\"Z\" npoints=\"" << nz << "\" min=\"" << zmin << "\" max=\"" << zmin + (nz - 1) * dz << "\" units=\"mm\"/>\n"
    << "               </coordinate>\n"
    << "               <field unit=\"gauss\"/>\n"
    << "               <interpolation type=\"linear\"/>\n"
    << "               <shift z=\"0\" units=\"cm\"/>\n"
    << "       </map>\n"
    << "</mfield>\n";
  double I = 0;
  for (int i = 0; i < nx; i++) {
    double x = xmin + i * dx;
    for (int j = 0; j < nx; j++) {
      double y = xmin + j * dx;
      double fr = f.Eval(std::sqrt(x * x + y * y)) / f0;
      for (int k = 0; k < nz; k++) {
        double zz = zmin + k * dz;
        double bx = Bz(zz) * fr;
        o << x << "\t" << y << "\t" << zz << "\t" << Form("%.2f", bx) << "\t0\t0\n";
        if (x == 0 && y == 0 && k > 0) I += 0.5 * (Bz(zz) + Bz(zz - dz)) * dz / 10.;
      }
    }
  }
  o.close();
  printf("FWHM midpoint at map z = %.2f mm\n", zc * 10);
  printf("wrote %s: %d x %d x %d points, z %.0f..%.0f mm\n", out, nx, nx, nz, zmin, zmin + (nz - 1) * dz);
  printf("on-axis BdL of the map grid: %.0f G cm = %.5f T m; B(0,0,FWHM midpoint) = %.1f G\n", I, I * 1e-6, Bz(zc * 10));
}
