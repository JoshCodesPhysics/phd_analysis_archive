#ifndef _PLOT_HEADER
#define _PLOT_HEADER

#include "fit_results.h"
#include "input_data.h"
#include "RooAddPdf.h"
#include "RooExponential.h"
#include "RooFormulaVar.h"
#include "RooGaussian.h"
#include "RooRealVar.h"
#include "ROOT/RDataFrame.hxx"
#include "TChain.h"
#include "TFile.h"
#include "TLatex.h"
#include "TLine.h"
#include "TMultiGraph.h"
#include "tmva_objects.h"
#include "TObjString.h"
#include "TPad.h"
#include "TROOT.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"

#include <algorithm>
#include <boost/algorithm/string/replace.hpp>
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <math.h>
#include <string>
#include <vector>


ROOT::RDF::RNode generate_node(
    input_data generic_inputs,
    tmva_objects tmva_info,
    ROOT::RDF::RNode* optional_input_node = nullptr,
    bool apply_mva_or_not = false
);


TH1D* generate_histogram(ROOT::RDF::RNode node, input_data generic_inputs);

RooRealVar* generate_observable(input_data generic_inputs);


std::string generate_data_type(input_data generic_inputs);


bool check_fit_convergence(const RooFitResult* fit_result, input_data generic_inputs);

int calc_total_yield(fit_objects fitted_objects, input_data generic_inputs, int s_b_or_sb);

double calc_total_yield_error(fit_objects fitted_objects, input_data generic_inputs, int s_b_or_sb);

yield_outputs yield_calculations(input_data generic_inputs, fit_objects fitted_objects);

void make_raw_mass_dist_plots(input_data generic_inputs, tmva_objects tmva_info);

fit_objects generate_and_fit_model(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::string unique_name_addon = "",
    ROOT::RDF::RNode* optional_input_node = nullptr,
    bool apply_mva_or_not = false,
    bool charmless_background_fit = false
);


std::vector<double> prepare_cuts(double cut_start, double cut_stop, int number_of_cuts);


yield_outputs fit_and_calculate_yields(input_data generic_inputs, tmva_objects tmva_info);


std::string cut_string_generate(
    std::string cut_variable,
    double cut_value,
    std::string inequality_symbol,
    std::string additional_cuts = "true"
);


void calculate_and_plot_yield_vs_cut(input_data generic_inputs, tmva_objects tmva_info);


std::string generate_plot_filename(input_data generic_inputs);

double max_bin_height(RooDataHist* roo_data_hist);

void name_file_and_plot(input_data generic_inputs, tmva_objects tmva_info, std::string unique_name_addon = "");


void tim_plotting_method(fit_objects fitted_objects, int ymax, std::string plot_full_path);


void fit_and_plot_with_tim_method(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::string unique_name_addon = ""
);


#endif
