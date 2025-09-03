#ifndef _PRS_ACCESSORIES
#define _PRS_ACCESSORIES

#include "BinnedSPlot.h"
#include "input_data.h"
#include "RooAbsCategory.h"
#include "RooAbsData.h"
#include "RooArgList.h"
#include "RooArgSet.h"
#include "RooCategory.h"
#include "RooDataHist.h"
#include "RooDataSet.h"
#include "RooFitResult.h"
#include "RooMinimizer.h"
#include "RooPlot.h"
#include "RooPrintable.h"
#include "RooRealVar.h"
#include "RooSimultaneous.h"
#include "ROOT/RDataFrame.hxx"
#include "signal_plot_toolkit.h"
#include "TChain.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TGraph2D.h"
#include "TKey.h"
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
#include <map>
#include <string>

template <class return_type = RooRealVar>
std::vector<return_type*> get_pdf_variables(RooAbsPdf* pdf);
std::vector<RooRealVar*> get_pdf_variables(RooAbsPdf* pdf);

void assign_sim_pdf_parameters(const RooFitResult* fitresult, RooSimultaneous* sim_pdf);

void plot_pull_dists(input_data generic_inputs, double_vectors pull_data);

void collate_parallel_results(input_data generic_inputs);

#endif