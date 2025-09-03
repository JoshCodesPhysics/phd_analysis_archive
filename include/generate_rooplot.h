#ifndef _ROOPLOT_HEADER
#define _ROOPLOT_HEADER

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
#include "TLegend.h"
#include "TLine.h"
#include "TMultiGraph.h"
#include "TObjString.h"
#include "TPad.h"
#include "TROOT.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"
#include "TGaxis.h"

#include <algorithm>
#include <boost/algorithm/string/replace.hpp>
#include <fstream>
#include <functional>
#include <iostream>
#include <math.h>
#include <string>
#include <vector>


double plot_on_canvas(
    fit_objects fitted_objects,
    int ymax,
    input_data generic_inputs,
    TCanvas* canvas,
    int no_split_or_positive_negative
);

#endif
