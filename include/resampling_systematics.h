#ifndef _RESAMPLING_SYSTEMATICS
#define _REAMPLING_SYSTEMATICS

#include "input_data.h"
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
#include "tmva_objects.h"
#include "TObjString.h"
#include "TRandom3.h"
#include "TROOT.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"

#include <algorithm>
#include <bits/stdc++.h>
#include <boost/algorithm/string/replace.hpp>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <math.h>
#include <string>

void generate_seeded_files(input_data generic_inputs, tmva_objects tmva_info);

void multiple_seed_akpi_dist(input_data generic_inputs, tmva_objects tmva_info);

void multiple_seed_apid_dist(input_data generic_inputs, tmva_objects tmva_info);

void generate_seeded_files_indiv_track(
    input_data generic_inputs,
    tmva_objects tmva_info,
    ROOT::RDF::RNode& rnode,
    std::string path
);

void multiple_seed_indiv_track_pid_requirements_dist(input_data generic_inputs, tmva_objects tmva_info);

void multiple_mc_weighting_apid_akpi_dist(input_data generic_inputs, tmva_objects tmva_info);

#endif