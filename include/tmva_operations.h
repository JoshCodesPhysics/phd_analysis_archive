#ifndef _TMVA_HEADER
#define _TMVA_HEADER

#include "input_data.h"
#include "RooDataHist.h"
#include "RooRandom.h"
#include "RooRealVar.h"
#include "ROOT/RDataFrame.hxx"
#include "TChain.h"
#include "TClass.h"
#include "TControlBar.h"
#include "TFile.h"
#include "TKey.h"
#include "TList.h"
#include "TMVA/DataLoader.h"
#include "TMVA/Factory.h"
#include "TMVA/Reader.h"
#include "TMVA/RReader.hxx"
#include "TMVA/TMVAGui.h"
#include "TMVA/Tools.h"
#include "TMVA/Types.h"
#include "tmva_objects.h"
#include "TObjString.h"
#include "TROOT.h"
#include "TStopwatch.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"

#include <algorithm>
#include <boost/algorithm/string/replace.hpp>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <string>

typedef std::map<std::string, std::tuple<std::string, TMVA::Types::EMVA, int>> map_method;
typedef std::map<std::string, std::tuple<std::string, std::string, int, int, int>> map_variables;
typedef std::tuple<unsigned, uint64_t, unsigned> randomkey_t;

void output_string_gen(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::string new_column,
    std::string& output_treename,
    std::string& output_filename,
    std::string mag_polarity = ""
);

std::string generate_selection(tmva_objects tmva_info, bool mc_or_rd, bool include_mva);

void read_variables(map_variables& variable_map, std::string variable_file, int& number_of_lines);


void train_methods(
    std::string method_input_file,
    std::string variable_input_file,
    std::vector<TString> io_tstrings,
    double signal_weight,
    double background_weight,
    TCut signal_cut,
    TCut background_cut,
    const char* extra_mc_cut
);

ROOT::RDF::RNode apply_mva(
    tmva_objects tmva_info,
    ROOT::RDF::RNode rnode,
    const std::string& mva_name = "MVA",
    const std::map<std::string, std::string>& aliases = {}
);

ROOT::RDF::RNode add_charge_blinded_branch(
    tmva_objects tmva_info,
    ROOT::RDF::RNode rnode,
    std::map<randomkey_t, int> charge_map,
    int unique_seed = 1
);


std::vector<std::string>
handle_snapshot(input_data generic_inputs, tmva_objects tmva_info, std::vector<int> unique_seeds = {});


std::vector<std::string> one_or_multiple_branches(input_data generic_inputs, tmva_objects tmva_info);


void cut_mva_classifier(input_data generic_inputs, tmva_objects tmva_info);


#endif