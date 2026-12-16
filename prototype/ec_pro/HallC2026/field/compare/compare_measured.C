// Compare the measured on-axis Bx(z) of the Hall C permanent magnet
// (measured_Bx_vs_z.csv, from extract_measured.py) with the gemc map
// ../halbach_11ring_4col_field_map.dat (Bx(x,y), uniform in z over 0-330 mm).
// The map's on-axis value is aligned on the midpoint of the measured FWHM.
//
// run (host ROOT, PNG): root -l -b -q compare_measured.C
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>

void compare_measured(const char *meas = "measured_Bx_vs_z.csv",
                      const char *map  = "../halbach_11ring_4col_field_map.dat",
                      const char *png  = "compare_measured.png")
{
  // --- measured scan
  std::vector<double> z, b;
  std::ifstream fm(meas);
  std::string line;
  while (std::getline(fm, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream s(line);
    double sx, sz, zz, bb;
    if (s >> sx >> sz >> zz >> bb) { z.push_back(zz); b.push_back(bb); }
  }
  const int n = z.size();

  // --- map: on-axis Bx and z extent (mm -> cm)
  double B0 = 0, zmin = 1e9, zmax = -1e9;
  std::ifstream fmap(map);
  bool data = false;
  while (std::getline(fmap, line)) {
    if (line.find("</mfield>") != std::string::npos) { data = true; continue; }
    if (!data) continue;
    std::istringstream s(line);
    double x, y, zz, bx, by, bz;
    if (!(s >> x >> y >> zz >> bx >> by >> bz)) continue;
    zmin = std::min(zmin, zz / 10.); zmax = std::max(zmax, zz / 10.);
    if (x == 0 && y == 0) B0 = bx;
  }
  const double Lmap = zmax - zmin;

  // --- measured quantities
  double I = 0, Bmax = 0, zpk = 0;
  std::vector<double> cum(n, 0.);
  for (int i = 0; i < n; i++) {
    if (b[i] > Bmax) { Bmax = b[i]; zpk = z[i]; }
    if (i > 0) { I += 0.5 * (b[i] + b[i - 1]) * (z[i] - z[i - 1]); cum[i] = I; }
  }
  // FWHM edges by linear interpolation
  double zl = 0, zr = 0;
  for (int i = 1; i < n; i++) {
    double h = Bmax / 2;
    if (b[i - 1] < h && b[i] >= h) zl = z[i - 1] + (h - b[i - 1]) / (b[i] - b[i - 1]) * (z[i] - z[i - 1]);
    if (b[i - 1] >= h && b[i] < h) zr = z[i - 1] + (h - b[i - 1]) / (b[i] - b[i - 1]) * (z[i] - z[i - 1]);
  }
  const double zc = 0.5 * (zl + zr);
  const double a = zc - Lmap / 2, e = zc + Lmap / 2;  // map box, aligned
  // measured integral inside the aligned box
  double Iin = 0;
  for (int i = 1; i < n; i++) {
    double lo = std::max(z[i - 1], a), hi = std::min(z[i], e);
    if (hi <= lo) continue;
    double bl = b[i - 1] + (b[i] - b[i - 1]) * (lo - z[i - 1]) / (z[i] - z[i - 1]);
    double bh = b[i - 1] + (b[i] - b[i - 1]) * (hi - z[i - 1]) / (z[i] - z[i - 1]);
    Iin += 0.5 * (bl + bh) * (hi - lo);
  }
  const double Imap = B0 * Lmap;
  auto at = [&](double zz) {  // measured B at zz
    for (int i = 1; i < n; i++) if (z[i] >= zz) return b[i - 1] + (b[i] - b[i - 1]) * (zz - z[i - 1]) / (z[i] - z[i - 1]);
    return 0.;
  };

  printf("scan: %d points, z %.2f .. %.2f cm\n", n, z.front(), z.back());
  printf("measured: Bmax %.1f G at z=%.2f cm, B(zc) %.1f G\n", Bmax, zpk, at(zc));
  printf("measured: BdL %.0f G cm = %.5f T m, L_eff = BdL/Bmax %.2f cm\n", I, I * 1e-6, I / Bmax);
  printf("measured: FWHM %.2f .. %.2f cm, width %.2f cm, midpoint zc %.2f cm\n", zl, zr, zr - zl, zc);
  printf("measured: B at box edges (zc -+ %.1f cm): %.1f / %.1f G (%.0f%% / %.0f%% of Bmax)\n",
         Lmap / 2, at(a), at(e), 100 * at(a) / Bmax, 100 * at(e) / Bmax);
  printf("map: B0(r=0) %.1f G, z %.1f..%.1f cm, L %.1f cm, BdL %.0f G cm = %.5f T m\n",
         B0, zmin, zmax, Lmap, Imap, Imap * 1e-6);
  printf("map/meas: B0/Bmax %.4f, BdL %.4f (scale to match BdL %.4f), L %.4f\n",
         B0 / Bmax, Imap / I, I / Imap, Lmap / (I / Bmax));
  printf("measured BdL inside aligned box %.0f G cm (%.1f%%), outside %.0f G cm (%.1f%%)\n",
         Iin, 100 * Iin / I, I - Iin, 100 * (I - Iin) / I);
  printf("map BdL inside box / measured inside box: %.4f\n", Imap / Iin);
  printf("p kick 0.3*BdL: measured %.2f MeV/c, map %.2f MeV/c\n", 0.3 * I * 1e-6 * 1e3, 0.3 * Imap * 1e-6 * 1e3);

  // --- plot
  gStyle->SetOptStat(0);
  TCanvas *c = new TCanvas("c", "c", 900, 900);
  c->Divide(1, 2, 0, 0);

  c->cd(1); gPad->SetGrid(); gPad->SetTopMargin(0.08); gPad->SetLeftMargin(0.12); gPad->SetRightMargin(0.04);
  TGraph *gm = new TGraph(n, z.data(), b.data());
  gm->SetTitle("Hall C permanent magnet: on-axis B_{x};z (cm);B_{x} (G)");
  gm->SetLineColor(kBlue + 1); gm->SetLineWidth(2);
  TGraph *gp = new TGraph();
  gp->SetPoint(0, z.front(), 0); gp->SetPoint(1, a, 0); gp->SetPoint(2, a, B0);
  gp->SetPoint(3, e, B0); gp->SetPoint(4, e, 0); gp->SetPoint(5, z.back(), 0);
  gp->SetLineColor(kRed + 1); gp->SetLineWidth(2); gp->SetLineStyle(2);
  gm->GetYaxis()->SetRangeUser(0, 2700);
  gm->GetXaxis()->SetLimits(-40, 40);
  gm->GetYaxis()->SetTitleOffset(1.2);
  gm->Draw("AL"); gp->Draw("L same");
  TLegend *l = new TLegend(0.14, 0.76, 0.62, 0.91);
  l->AddEntry(gm, Form("measured, #intBdz = %.4f T m", I * 1e-6), "l");
  l->AddEntry(gp, Form("map (r=0), #intBdz = %.4f T m", Imap * 1e-6), "l");
  l->SetTextSize(0.035); l->Draw();

  c->cd(2); gPad->SetGrid(); gPad->SetBottomMargin(0.12); gPad->SetLeftMargin(0.12); gPad->SetRightMargin(0.04);
  std::vector<double> cm(n);
  for (int i = 0; i < n; i++) cm[i] = cum[i] * 1e-6;
  TGraph *hm = new TGraph(n, z.data(), cm.data());
  TGraph *hp = new TGraph();  // map running integral: 0, linear ramp, flat
  hp->SetPoint(0, z.front(), 0); hp->SetPoint(1, a, 0);
  hp->SetPoint(2, e, Imap * 1e-6); hp->SetPoint(3, z.back(), Imap * 1e-6);
  hm->SetTitle(";z (cm);running #int B_{x} dz (T m)");
  hm->GetXaxis()->SetLimits(-40, 40);
  hm->SetLineColor(kBlue + 1); hm->SetLineWidth(2);
  hp->SetLineColor(kRed + 1); hp->SetLineWidth(2); hp->SetLineStyle(2);
  hm->GetYaxis()->SetRangeUser(0, 0.075);
  hm->GetYaxis()->SetTitleOffset(1.2);
  hm->Draw("AL"); hp->Draw("L same");

  c->SaveAs(png);
}
