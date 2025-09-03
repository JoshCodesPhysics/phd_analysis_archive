#ifndef _TOY_OBJECTS
#define _TOY_OBJECTS

#include "RooAbsCategory.h"
#include "RooAbsData.h"
#include "RooArgList.h"
#include "RooArgSet.h"
#include "RooCategory.h"
#include "RooDataHist.h"
#include "RooDataSet.h"
#include "RooFitResult.h"
#include "RooMCStudy.h"
#include "RooMinimizer.h"
#include "RooPrintable.h"
#include "RooRealVar.h"
#include "RooSimultaneous.h"
#include "ROOT/RDataFrame.hxx"
#include "shared_parameters.h"
#include "TCanvas.h"
#include "TChain.h"
#include "TFile.h"
#include "TH1.h"
#include "TH1D.h"
#include "TObjString.h"
#include "TROOT.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"

#include <algorithm>
#include <bits/stdc++.h>
#include <boost/algorithm/string/replace.hpp>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <math.h>
#include <string>

struct toy_objects
{
    std::vector<RooDataHist*> _sample_datasets;
    std::vector<RooFitResult*> _sample_fits;
    RooDataSet* _fit_dataset;
    int _num_convergent_samples;
    double _initial_acp_b0;
    double _initial_acp_bs;

    toy_objects() {};
    toy_objects(std::vector<RooDataHist*>, std::vector<RooFitResult*>, int, RooRealVar*, RooCategory*, double, double, shared_parameters*);
    toy_objects(const toy_objects&);
    toy_objects operator=(const toy_objects&);
    ~toy_objects() {};
};
#endif
