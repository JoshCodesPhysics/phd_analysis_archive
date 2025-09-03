#ifndef _ARAW_SEED_STUDY
#define _ARAW_SEED_STUDY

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
#include "TMVA/DataLoader.h"
#include "TMVA/Factory.h"
#include "TMVA/TMVAGui.h"
#include "TMVA/Tools.h"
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

void plot_acp_seed_dist(input_data generic_inputs, std::vector<double> acp_distribution, std::string varname);

std::tuple<double, double, double> mean_stddev_rms_calc(std::vector<double> acp_distribution);

void multiple_seed_acp_dist(input_data generic_inputs, tmva_objects tmva_info);

#endif