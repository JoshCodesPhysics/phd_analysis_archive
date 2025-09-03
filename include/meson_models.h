#ifndef _MODEL_HEADER
#define _MODEL_HEADER

#include "general_model.h"
#include "input_data.h"
#include "RooAddPdf.h"
#include "RooExponential.h"
#include "RooGaussian.h"
#include "RooRealVar.h"
#include "ROOT/RDataFrame.hxx"
#include "RooUnblindPrecision.h"
#include "shared_parameters.h"
#include "TChain.h"
#include "TFile.h"
#include "TObjString.h"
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

struct dmeson_model : public general_model
{
    RooRealVar* _sigma0;
    RooRealVar* _mean0;
    RooRealVar* _sigma1;
    RooRealVar* _mean1;
    RooRealVar* _gaussian0_frac;
    RooGaussian* _gaussian0;
    RooGaussian* _gaussian1;
    RooAddPdf* _combined_sig_pdf;
    RooAddPdf* _sig_plus_back_pdf;

    dmeson_model();
    dmeson_model(input_data generic_inputs, RooRealVar* observable, std::string unique_name_addon = "");
    ~dmeson_model() {};
    RooGaussian* get_gaussian(bool first_or_second);
    void delete_model();
};

struct bmeson_model : public general_model
{
    // B0 and combinatorial raw yields inherited from general model
    RooFormulaVar* _b0_acp_signal_yield;
    RooFormulaVar* _bs_acp_signal_yield;
    RooRealVar* _acp_b0;
    RooRealVar* _acp_bs;
    RooAbsPdf* _b0_extended_cruijff_signal;
    RooAbsArg* _b0_extended_cruijff_yield;
    RooAbsPdf* _bs_extended_cruijff_signal;
    // RooRealVar* _bs_extended_cruijff_yield;
    RooAbsArg* _bs_extended_cruijff_yield;
    RooAbsPdf* _b0_hilldini_background;
    RooAbsArg* _b0_hilldini_yield;
    RooAbsArg* _excluded_cruijff_yield;

    bmeson_model();
    bmeson_model(
        input_data generic_inputs,
        RooRealVar* observable,
        std::string unique_name_addon = "",
        bool charmless_background_fit = false
    );
    bmeson_model(
        input_data generic_inputs,
        RooRealVar* observable,
        shared_parameters shared_params,
        std::string ds_charge,
        std::string unique_name_addon = "",
        double hilldini_sigma_p = 8.84317
    );
    ~bmeson_model() {};
    RooAbsPdf* get_cruijff(bool b0_or_bs_cruijff);
    RooAbsArg* get_b0_cruijff_yield();
    RooAbsArg* get_bs_cruijff_yield();
    RooAbsPdf* get_b0_hilldini();
    void delete_model();
    void print_formula_yield(input_data generic_inputs);
};

#endif
