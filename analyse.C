// analyse.C  -- pass 2: apply the chosen cuts, extract results with statistical errors
// usage: root -l -b -q 'analyse.C("fits.txt")'
// fits.txt columns: v [um/ns], theta [deg], b [cm], Rbest [ns^2], Rnext [ns^2]
// Output: plots/results.png, results.txt

#include "TTree.h"
#include "TCanvas.h"
#include "TH1D.h"
#include "TF1.h"
#include "TStyle.h"
#include "TSystem.h"
#include <cstdio>

// ---- thresholds chosen with explore.C ----
const double RBEST_MAX = 0.8;    // ns^2, inside the empty gap 0.6-0.85 of Rbest (bad fits above)
const double DELTA_MIN = 0.1;    // ns^2, rejects ambiguous events (Rnext - Rbest ~ 0)

void analyse(const char* fn = "fits.txt", long long nRead = 1000000) {
    gSystem->mkdir("plots", true);
    gStyle->SetOptStat(1110);
    gStyle->SetOptFit(1111);

    TTree* t = new TTree("t", "fits");
    t->ReadFile(fn, "v/D:theta/D:b/D:Rbest/D:Rnext/D");
    const long long nAll = t->GetEntries();

    const TString cutR = TString::Format("Rbest < %g", RBEST_MAX);
    const TString cutD = TString::Format("(Rnext - Rbest) > %g", DELTA_MIN);
    const TString cut  = cutR + " && " + cutD; 

    // rejection bookkeeping
    const long long nPassR             = t->GetEntries(cutR);
    const long long nPassAll           = t->GetEntries(cut);
    const long long fitRejection       = nRead - nAll;
    const long long RbestRejection     = nAll - nPassR;
    const long long ambiguityRejection = nPassR - nPassAll;
    const long long totalRejection     = fitRejection + RbestRejection + ambiguityRejection;

    TH1D* hv  = new TH1D("hv",  "Drift velocity;v [#mum/ns];events", 70, 48.9, 49.7);
    TH1D* hth = new TH1D("hth", "Track angle;#theta [deg];events", 90, -12.0, 15);
    t->Draw("v>>hv",      cut, "goff");
    t->Draw("theta>>hth", cut, "goff");

    const double outside = hv->GetBinContent(0) + hv->GetBinContent(hv->GetNbinsX() + 1);
    if (outside > 0) std::printf("WARNING: %.0f v entries outside histogram range\n", outside);

    // theta: two-pass Gaussian fit (full range, then mean +/- 2.5 sigma)
    hth->Fit("gaus", "Q");
    TF1* g = hth->GetFunction("gaus");
    const double m = g->GetParameter(1), s = g->GetParameter(2);
    hth->Fit("gaus", "Q", "", m - 3 * s, m + 3 * s);
    g = hth->GetFunction("gaus");

    // v: histogram mean, error RMS/sqrt(N); no Gaussian fit (v distribution is comb-like)
    const long long nKept = nPassAll;

    FILE* out = std::fopen("results.txt", "w");
    for (FILE* f : {stdout, out}) {
        std::fprintf(f, "==== results: %s ====\n", fn);
        std::fprintf(f, "cut: %s\n", cut.Data());
        std::fprintf(f, "events read                     : %8lld\n", nRead);
        std::fprintf(f, "  rejected, no plausible fit    : %8lld (%.3f%%)\n", fitRejection, 100.0 * fitRejection / nRead);
        std::fprintf(f, "  rejected, Rbest >= %-5g ns^2 : %8lld (%.3f%%)\n", RBEST_MAX, RbestRejection, 100.0 * RbestRejection / nRead);
        std::fprintf(f, "  rejected, ambiguous (D<=%g)  : %8lld (%.3f%%)\n", DELTA_MIN, ambiguityRejection, 100.0 * ambiguityRejection / nRead);
        std::fprintf(f, "  rejected, total               : %8lld (%.3f%%)\n", totalRejection, 100.0 * totalRejection / nRead);
        std::fprintf(f, "events kept                     : %8lld (%.2f%%)\n", nKept, 100.0 * nKept / nRead);
        std::fprintf(f, "v mean      = %.5f +/- %.5f um/ns  (RMS %.5f)\n",
                     hv->GetMean(), hv->GetMeanError(), hv->GetRMS());
        std::fprintf(f, "theta mean  = %.5f +/- %.5f deg\n", g->GetParameter(1), g->GetParError(1));
        std::fprintf(f, "theta sigma = %.5f +/- %.5f deg\n", g->GetParameter(2), g->GetParError(2));
        std::fprintf(f, "fit chi2/ndf = %.1f / %d\n", g->GetChisquare(), g->GetNDF());
    }
    std::fclose(out);

    TCanvas* c = new TCanvas("c", "results", 1200, 500);
    c->Divide(2, 1);
    c->cd(1); hv->Draw();
    c->cd(2); hth->Draw();
    c->SaveAs("plots/results.png");
}