#ifndef _BACKGROUND_PLOTS
#define _BACKGROUND_PLOTS

#include "input_data.h"
#include "ROOT/RDataFrame.hxx"
#include "TChain.h"
#include "TFile.h"
#include "TLine.h"
#include "TMultiGraph.h"
#include "tmva_objects.h"
#include "TObjString.h"
#include "TPad.h"
#include "TROOT.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"

#include <format>

void background_studies(input_data generic_inputs, tmva_objects tmva_info);

void exchanged_track_background(input_data generic_inputs, tmva_objects tmva_info);

void swapped_track_background(input_data generic_inputs, tmva_objects tmva_info);
#endif