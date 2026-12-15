// TOF pi/K separation at fixed momenta, and the best pion cut:
// the loosest cut (highest pion efficiency) with kaons passing it <= maxcont of the selected pions, Npi:NK = ratio:1.
// Each pad: TOF m^2 (toy MC, t = d/(c beta) + gaus(sigma)), pi/K separation line (dashed, where the pi and K
// distributions cross: equal counts, t = midpoint + sigma^2 ln(ratio)/dt) and best cut (solid).
// Top row pi:K = ratio1:1, bottom row ratio2:1; columns p1, p2, p3.
// root -l -b -q 'tofcut.C(100,786,10,20,0.01,3,3.5,4)'   sigma in ps, d in cm (786 = SIDIS FA, see tofpid.C), three momenta in GeV

const double c_cm_ns = 29.9792458, M_pi_ = 0.13957, M_k_ = 0.49368;

double tof(double p, double m, double d) { return d / c_cm_ns * sqrt(p*p + m*m) / p; }
double m2rec(double p, double t, double d) { double b = d/(c_cm_ns*t); return p*p*(1/(b*b)-1); }
double Q(double x) { return 0.5*TMath::Erfc(x/sqrt(2.)); } // one-sided Gaussian tail
// pion cut t < tc: pion efficiency and K/pi in the pion sample
double effpi(double tc, double tpi, double s) { return 1-Q((tc-tpi)/s); }
double cont(double tc, double tpi, double tK, double s, double ratio) { return Q((tK-tc)/s)/(ratio*effpi(tc, tpi, s)); }

void tofcut(double sigma_ps = 100, double d = 786, double ratio1 = 10, double ratio2 = 20, double maxcont = 0.01,
            double p1 = 3, double p2 = 3.5, double p3 = 4)
{
  gStyle->SetOptStat(0);
  double s = sigma_ps/1000., pp[3] = {p1, p2, p3}, rr[2] = {ratio1, ratio2};
  TRandom3 rnd(1);
  TCanvas *c = new TCanvas("c", "tof cut", 1500, 900);
  c->Divide(3, 2);
  for (int r = 0; r < 2; r++) {
    double ratio = rr[r];
    int Npi = 1000000, NK = int(Npi/ratio);
    printf("sigma %.0f ps, d %.0f cm, pi:K = %.0f:1, K/pi in pion sample <= %.3f\n", sigma_ps, d, ratio, maxcont);
    for (int i = 0; i < 3; i++) {
      int id = 3*r+i;
      double p = pp[i], tpi = tof(p, M_pi_, d), tK = tof(p, M_k_, d), dt = tK-tpi;
      double tsep = 0.5*(tpi+tK) + s*s*log(ratio)/dt; // ratio*gaus(t-tpi) = gaus(t-tK)
      // best cut: K/pi rises with tc, find the largest tc with K/pi <= maxcont
      double lo = tpi-8*s, hi = tK+2*s;
      for (int k = 0; k < 200; k++) { double m = 0.5*(lo+hi); if (cont(m, tpi, tK, s, ratio) <= maxcont) lo = m; else hi = m; }
      double tbest = lo, m2sep = m2rec(p, tsep, d), m2best = m2rec(p, tbest, d);

      TH1D *hpi = new TH1D(Form("hpi%d", id), "", 200, -1.5, 1.5), *hK = (TH1D*)hpi->Clone(Form("hK%d", id));
      double npass = 0, kpass = 0;
      for (int j = 0; j < Npi; j++) { double t = rnd.Gaus(tpi, s); hpi->Fill(m2rec(p, t, d)); if (t < tbest) npass++; }
      for (int j = 0; j < NK;  j++) { double t = rnd.Gaus(tK,  s); hK ->Fill(m2rec(p, t, d)); if (t < tbest) kpass++; }
      printf("p %.1f GeV: dt %.3f ns = %.2f sigma, sigma(m2) %.3f GeV^2 | separation line m2<%.3f: pi eff %.4f, K/pi %.4f"
             " | best m2<%.3f: pi eff %.4f, K/pi %.4f (MC %.4f, %.4f)\n",
             p, dt, dt/s, 2*p*p*s*c_cm_ns/d, m2sep, effpi(tsep, tpi, s), cont(tsep, tpi, tK, s, ratio),
             m2best, effpi(tbest, tpi, s), cont(tbest, tpi, tK, s, ratio), npass/Npi, kpass/npass);

      c->cd(id+1); gPad->SetLogy(); gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.03);
      hpi->SetTitle(Form("p = %g GeV, #pi:K = %.0f:1;TOF m^{2} (GeV^{2});counts", p, ratio));
      hpi->SetLineColor(kBlue+1); hpi->SetLineWidth(2);
      hK->SetLineColor(kRed+1); hK->SetLineWidth(2);
      TH1D *hKin = (TH1D*)hK->Clone(Form("hKin%d", id)); // kaons passing the best cut
      for (int k = hKin->FindBin(m2best); k <= hKin->GetNbinsX()+1; k++) hKin->SetBinContent(k, 0);
      hKin->SetFillColor(kRed-9);
      hpi->SetMinimum(1); hpi->SetMaximum(hpi->GetMaximum()*300);
      hpi->Draw("hist"); hKin->Draw("hist same"); hK->Draw("hist same"); hpi->Draw("hist same");
      double ytop = hpi->GetMaximum()/30;
      TLine *lmid = new TLine(m2sep, 1, m2sep, ytop); lmid->SetLineStyle(2); lmid->SetLineWidth(2); lmid->SetLineColor(kGray+2); lmid->Draw();
      TLine *lbest = new TLine(m2best, 1, m2best, ytop); lbest->SetLineWidth(3); lbest->SetLineColor(kGreen+2); lbest->Draw();
      TLegend *lg = new TLegend(0.16, 0.50, 0.60, 0.70);
      lg->SetTextSize(0.035); lg->SetBorderSize(0); lg->SetFillStyle(0);
      lg->AddEntry(hpi, Form("#pi (%d)", Npi), "l");
      lg->AddEntry(hK, Form("K (%d)", NK), "l");
      lg->AddEntry(hKin, "K passing the best cut", "f");
      lg->AddEntry(lmid, "#pi/K separation line (equal counts)", "l");
      lg->AddEntry(lbest, Form("best cut, K/#pi = %.2f", maxcont), "l");
      lg->Draw();
      TLatex t; t.SetNDC(); t.SetTextSize(0.035);
      t.DrawLatex(0.16, 0.84, Form("#sigma_{t} = %.0f ps, d = %.0f cm, #pi:K = %.0f:1", sigma_ps, d, ratio));
      t.DrawLatex(0.16, 0.79, Form("#Deltat_{K#pi} = %.3f ns = %.2f #sigma_{t}", dt, dt/s));
      t.DrawLatex(0.16, 0.74, Form("best cut m^{2} < %.3f: #pi eff %.3f", m2best, effpi(tbest, tpi, s)));
    }
  }
  c->SaveAs(Form("tofcut_sigma%.0fps_%.0fto1_%.0fto1_p%g_%g_%g.pdf", sigma_ps, ratio1, ratio2, p1, p2, p3));
}
