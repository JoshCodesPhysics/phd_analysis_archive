#ifndef _SHARED_PARAMETERS
#define _SHARED_PARAMETERS

#include "input_data.h"
#include "RooAddPdf.h"
#include "RooExponential.h"
#include "RooFormulaVar.h"
#include "RooGaussian.h"
#include "RooRealVar.h"
#include "ROOT/RDataFrame.hxx"
#include "RooUnblindPrecision.h"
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

struct shared_parameters
{
    RooRealVar* _acp_b0;
    RooRealVar* _acp_bs;
    RooRealVar* _combinatorial_parameter;
    RooRealVar* _b0_extended_cruijff_yield;
    RooRealVar* _bs_extended_cruijff_yield;
    // RooFormulaVar* _bs_extended_cruijff_yield;
    RooAbsPdf* _b0_extended_cruijff_signal;
    RooAbsPdf* _bs_extended_cruijff_signal;

    shared_parameters();
    // shared_parameters(const shared_parameters& shared);
    shared_parameters(input_data generic_inputs, RooRealVar* observable, std::string unique_name_addon = "");

    // shared_parameters operator=(const shared_parameters& shared);
    ~shared_parameters()
    {
    }

    RooRealVar* get_acp(bool b0_or_bs);
    RooRealVar* get_combinatorial_param();
    RooRealVar* get_b0_yield_param();
    RooRealVar* get_bs_yield_param();
    RooAbsPdf* get_signal(bool b0_or_bs);
};

#endif
