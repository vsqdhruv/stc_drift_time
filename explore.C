// explore.C  -- pass 1: look at the uncut distributions and choose cut thresholds
// usage: root -l -q 'explore.C("fits.txt","off0")'
// fits.txt columns: v [um/ns], theta [deg], b [cm], Rbest [ns^2], Rnext [ns^2]

#include "TTree.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TPad.h"
#include <cstdio>

void explore(const char* fn = "fits.txt") {
    gSystem->mkdir("plots", true);
    gStyle->SetOptStat(1110);   // stats box: num_entries, mean, stdev

    // read fitter output into ROOT Tree, one entry per good event
    TTree* t = new TTree("t", "fits");
    t->ReadFile(fn, "v/D:theta/D:b/D:Rbest/D:Rnext/D");
    const long long n = t->GetEntries();
    std::printf("file %s: %lld entries\n", fn, n);

    // ---- pre-cut distributions ---- //
    TCanvas* c = new TCanvas("c", "explore", 1200, 900);
    c->Divide(2, 2);
    // velocity and beam inclination distributions
    c->cd(1); 
    t->Draw("v>>hv0(70,49,50)");
    c->cd(2);
    t->Draw("theta>>hth0(100,-20,20)");
    // best residual sum square distribution --- examines fit quality 
    c->cd(3);
    gPad->SetLogy(); // log y-axis to see sparse tail
    t->Draw("Rbest>>hR0(80,0,2)"); 
    // distribution of delta = Rnext - Rbest 
    // ambiguous tracks will have multiple fits that minimise residual
    c->cd(4); 
    gPad->SetLogy(); // log y-axis to see sparse tail
    t->Draw("log10(Rnext-Rbest+1e-6)>>hD0(120,-7,5)"); // delta = 0 -> spike at -6
    c->SaveAs(Form("plots/explore.png"));

    // ---- numbers used to justify thresholds and the time-offset choice ---- //
    // mean Rbest over all events (includes the bad-fit tail)
    double Rbest = 0, sumR = 0;
    t->SetBranchAddress("Rbest", &Rbest);
    for (long long i = 0; i < n; ++i) { t->GetEntry(i); sumR += Rbest; }
    std::printf("\nmean Rbest          = %.4f ns^2\n", sumR / n);
    std::printf("Rbest == 0          : %lld\n", t->GetEntries("Rbest==0"));    // exact fits
    std::printf("no runner-up (1e30) : %lld\n", t->GetEntries("Rnext>=1e29")); // only one plausible pattern

    // number of entries above each candidate Rbest cut
    std::printf("\nRbest tail (candidate RBEST_MAX):\n");
    for (double r : {0.5, 0.6, 0.7, 0.85, 1.0})
        std::printf("  Rbest > %-5.2f : %lld\n", r, t->GetEntries(Form("Rbest>%g", r)));

    // number of entries below each candidate delta cut
    std::printf("\nambiguity (candidate DELTA_MIN):\n");
    for (double d : {1e-6, 0.05, 0.1, 0.15, 0.2, 0.3})
        std::printf("  Rnext-Rbest < %-6g : %lld\n", d, t->GetEntries(Form("Rnext-Rbest<%g", d)));
}