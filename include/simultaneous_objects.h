#ifndef _SIMULTANEOUS_OBJECTS
#define _SIMULTANEOUS_OBJECTS

#include "fit_results.h"
#include "input_data.h"
#include "meson_models.h"
#include "RooAbsCategory.h"
#include "RooAbsData.h"
#include "RooAddPdf.h"
#include "RooArgList.h"
#include "RooArgSet.h"
#include "RooCategory.h"
#include "RooChi2MCSModule.h"
#include "RooDataHist.h"
#include "RooDataSet.h"
#include "RooExponential.h"
#include "RooFitResult.h"
#include "RooGaussian.h"
#include "RooGenericPdf.h"
#include "RooMCStudy.h"
#include "RooMinimizer.h"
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
#include "TMVA/DataLoader.h"
#include "TMVA/Factory.h"
#include "TMVA/TMVAGui.h"
#include "TMVA/Tools.h"
#include "tmva_objects.h"
#include "TObjString.h"
#include "toy_objects.h"
#include "TRandom3.h"
#include "TROOT.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"

#include <algorithm>
#include <bits/stdc++.h>
#include <boost/algorithm/string/replace.hpp>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <math.h>
#include <string>

struct simultaneous_objects
{
    fit_objects _positive_p3_fit_objs;
    fit_objects _negative_p3_fit_objs;
    RooRealVar* _observable;
    RooDataHist* _combined_rdatahist;
    std::map<std::string, TH1*> _histograms;
    bmeson_model* _positive_p3_model;
    bmeson_model* _negative_p3_model;
    RooCategory* _p3_charge;
    RooSimultaneous* _simultaneous_pdf;
    shared_parameters* _shared_params;
    double_vectors _pull_data;
    int _total_entries;

    simultaneous_objects();
    simultaneous_objects(
        input_data generic_inputs,
        std::map<std::string, TH1*> histograms,
        bmeson_model* positive_model,
        bmeson_model* negative_model,
        RooSimultaneous* simultaneous_pdf,
        shared_parameters* shared_params
    );
    simultaneous_objects(
        input_data generic_inputs,
        tmva_objects tmva_info,
        int charge_id_branch = 1,
        std::string unique_name_addon = "",
        double hilldini_sigma_p = 8.84317
    );

    ~simultaneous_objects()
    {
    }

    void set_combined_rdatahist(RooDataHist* combined_rdatahist);
    void set_hist_map(std::map<std::string, TH1*> histograms);
    void set_pdf(RooAddPdf* total_pdf, bool positive_or_negative);
    void set_simultaneous_pdf(RooSimultaneous* sim_pdf);
    void set_shared_params(shared_parameters* params);
    RooAddPdf* get_pdf(bool positive_or_negative);
    RooRealVar* get_observable();
    RooDataHist* get_combined_rdatahist();
    std::map<std::string, TH1*> get_hist_map();
    RooSimultaneous* get_simultaneous_pdf();
    shared_parameters* get_shared_params();
    RooCategory* get_charge_categories();
    double_vectors get_pull_data();

    RooFitResult* fit_pdfs(input_data generic_inputs);
    void plot_simultaneous(input_data generic_inputs, tmva_objects tmva_info);

    toy_objects generate_acp_toy_study(
        input_data generic_inputs,
        int samples,
        double fixed_b0 = 0,
        double fixed_bs = 0,
        bool fix_or_not = false
    );
    void pull_variance_width_distribution(
        input_data generic_inputs,
        int samples,
        std::vector<double> initial_acp_minmaxres,
        double b0bsacp_fixed[2]
    );
    void plot_pull_distributions(input_data generic_inputs);
    void plot_acp_toy_study(RooMCStudy* toy_study, input_data generic_inputs);
    void generate_and_plot_toy_mc_study(input_data generic_inputs, int samples, bool print_toy_sample);
};

void multiple_seed_acp_dist(input_data generic_inputs, tmva_objects tmva_info);

#endif
