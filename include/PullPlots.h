#ifndef _PULL_PLOT
#define _PULL_PLOT

#include "TCanvas.h"
#include "TH1.h"
#include "THStack.h"
#include "TPad.h"

#include <TDirectory.h>
#include <TLine.h>
#include <TPaveStats.h>
#include <TStyle.h>

struct PullPlot
{
    TCanvas* cnv;
    TPad* top;
    TPad* pull;
    double sf1;
    double sf2;
    static bool includeModelError;  //  = false;
    PullPlot(const std::string& name, const double& x0, const double& y0, const double& f, const double& margin = 0);
    PullPlot(
        TH1*,
        std::vector<TH1D*>,
        unsigned x = 500,
        unsigned y = 500,
        TH1D* pull = nullptr,
        std::string canvas_name = "cnv_pull"
    );
    TH1D* calculate_pull(TH1* data, TH1* model, bool includeModelError = false);
};

#endif