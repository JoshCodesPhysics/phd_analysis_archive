#ifndef _FIT_OBJECTS
#define _FIT_OBJECTS

#include "general_model.h"
#include "RooAbsCategory.h"
#include "RooAbsData.h"
#include "RooAddPdf.h"
#include "RooArgList.h"
#include "RooArgSet.h"
#include "RooCategory.h"
#include "RooDataHist.h"
#include "RooDataSet.h"
#include "RooExponential.h"
#include "RooFitResult.h"
#include "RooGaussian.h"
#include "RooGenericPdf.h"
#include "RooMCStudy.h"
#include "RooPlot.h"
#include "RooPrintable.h"
#include "RooRealVar.h"
#include "RooSimultaneous.h"
#include "ROOT/RDataFrame.hxx"
#include "TCanvas.h"
#include "TChain.h"
#include "TFile.h"
#include "TGraph2D.h"
#include "TH1.h"
#include "TH1D.h"
#include "TObjString.h"
#include "TRandom3.h"
#include "TROOT.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"

#include <algorithm>
#include <boost/algorithm/string/replace.hpp>
#include <fstream>
#include <functional>
#include <iostream>
#include <math.h>
#include <string>
#include <vector>

struct fit_objects
{
    TH1D* _histogram;
    RooArgList* _observable_and_yields;
    RooDataHist* _roo_data_hist;
    RooFitResult* _fit_result;
    general_model* _model;
    double _chi_squared;
    ROOT::RDF::RNode* _node;
    void calc_chisquared();
    void delete_fit();
    fit_objects();
    fit_objects(const fit_objects& fitted_objects);
    fit_objects(
        TH1D* histogram,
        RooArgList* observable_and_yields,
        RooDataHist* roo_data_hist,
        general_model* model,
        RooFitResult* fit_result,
        ROOT::RDF::RNode* node
    );
    fit_objects operator=(const fit_objects& fitted_objects);
    ~fit_objects() {};
};

struct yield_outputs
{
    double _significance{0};
    double _significance_error{0};
    double _sigyield_over_error{0};
    double _sigyield_over_error_error{0};
    int _total_signal_yield{0};
    double _total_signal_yield_error{0};
    int _total_background_yield{0};
    double _total_background_yield_error{0};
    int _total_yield{0};
    double _total_yield_error{0};

    yield_outputs(
        double significance,
        double sigyield_over_error,
        double total_signal_yield,
        int total_background_yield,
        int total_yield
    );
    yield_outputs(
        double significance,
        double significance_error,
        double sigyield_over_error,
        double sigyield_over_error_error,
        double total_signal_yield,
        double total_signal_yield_error,
        int total_background_yield,
        double total_background_yield_error,
        int total_yield,
        double total_yield_error
    );
    yield_outputs();
    yield_outputs(const yield_outputs& yield_results);
    yield_outputs operator=(const yield_outputs& yield_results);
    ~yield_outputs() {};
};

struct fit_results
{
    std::vector<yield_outputs> _yield_results;
    std::vector<fit_objects> _fit_object_results;
    double_vectors _efficiency_results;

    fit_results();
    fit_results(
        std::vector<yield_outputs> yield_results,
        std::vector<fit_objects> fit_object_results,
        double_vectors efficiency_results
    );
    fit_results(const fit_results& fit_outputs);
    fit_results& operator=(const fit_results& fit_outputs);
    ~fit_results() {};
};


#endif