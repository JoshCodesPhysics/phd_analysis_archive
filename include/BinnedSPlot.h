#ifndef Bu2D0H_BinnedSPlot
#define Bu2D0H_BinnedSPlot

class RooAbsReal;
class RooAbsPdf;
class RooFitResult;
class RooRealVar;
class RooSimultaneous;

#include "RooAbsPdf.h"
#include "RooAddPdf.h"
#include "RooBinning.h"
#include "RooDataHist.h"
#include "RooDataSet.h"
#include "RooFitResult.h"
#include "RooHist.h"
#include "RooMsgService.h"
#include "RooPlot.h"
#include "RooRealVar.h"
#include "splot.h"
#include "TDecompChol.h"
#include "THStack.h"
#include "TMatrixD.h"
#include "TTree.h"

#include <map>
#include <TCanvas.h>
#include <TH1D.h>
#include <TRandom3.h>
#include <tuple>
#include <vector>

namespace BinnedSPlot
{
    namespace detail
    {
        std::function<double(double)> make_function(RooAbsPdf* pdf, RooRealVar* var, double yield = 1);
        std::vector<std::pair<double, double>> convert_histogram(RooDataHist& data, RooRealVar* var);
        double integral_3p(std::function<double(double)>& f, const double& l, const double& h);
        TH1D* make_hist(RooAbsPdf* pdf, RooRealVar* var, const double& norm = 1);
        TH1D*
        generate(const std::string&, const std::function<double(double)>& fcn, const int& N, const int& nBins, const double& min, const double& max, TRandom3*);
    }

    splot make_sweights(RooDataHist& data, RooAddPdf* pdf, RooRealVar* var, double min, double max);
    splot make_sweights(RooDataHist& data, RooAddPdf* pdf, RooRealVar* var);
    std::tuple<TCanvas*, TH1D*, std::vector<TH1D*>, TH1D*> make_figure(
        RooDataHist& data,
        RooAbsPdf* pdf,
        RooRealVar* var,
        const unsigned rebin = 1,
        const double& bMin = -1,
        const double& bMax = -1
    );
}


#endif
