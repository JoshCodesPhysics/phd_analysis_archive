#ifndef _GENERAL_MODEL
#define _GENERAL_MODEL

#include "input_data.h"
#include "RooAddPdf.h"
#include "RooExponential.h"
#include "RooFormulaVar.h"
#include "RooGaussian.h"
#include "RooMinimizer.h"
#include "RooRandom.h"
#include "RooRealVar.h"
#include "ROOT/RDataFrame.hxx"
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

struct general_model
{
    RooAddPdf* _total_model;
    RooAddPdf* _signal_model;
    RooAddPdf* _background_model;
    RooAbsArg* _signal_yield;
    RooRealVar* _combinatorial_parameter;
    RooAbsArg* _combinatorial_yield;
    RooExponential* _combinatorial_background;
    RooArgList* _background_yields;

    general_model();
    general_model(input_data generic_inputs, RooRealVar* observable, std::string unique_name_addon = "");
    general_model(
        input_data generic_inputs,
        shared_parameters shared_params,
        RooRealVar* observable,
        std::string charge = "",
        std::string unique_name_addon = ""
    );
    ~general_model() {};
    RooAddPdf* get_total_model();
    RooAddPdf* get_signal_model();
    RooAddPdf* get_background_model();
    RooAbsArg* get_signal_yield();
    RooArgList* get_background_yields();
    RooExponential* get_combinatorial_background();
    RooFitResult* fit_to_hist(input_data generic_inputs, RooDataHist* roo_data_hist);
    virtual void delete_model() = 0;

    virtual RooGaussian* get_gaussian(bool first_or_second)
    {
        return nullptr;
    }

    virtual RooAbsPdf* get_cruijff(bool b0_or_bs_cruijff)
    {
        return nullptr;
    }

    virtual RooAbsArg* get_b0_cruijff_yield()
    {
        return nullptr;
    };

    // virtual RooRealVar* get_bs_cruijff_yield() {
    // 	return nullptr;
    // };
    virtual RooAbsArg* get_bs_cruijff_yield()
    {
        return nullptr;
    };

    virtual RooAbsPdf* get_b0_hilldini()
    {
        return nullptr;
    }
};

#endif