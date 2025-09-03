#ifndef _SWEIGHT_FIT
#define _SWEIGHT_FIT

#include "fit_results.h"
#include "input_data.h"
#include "ROOT/RDataFrame.hxx"
#include "tmva_objects.h"
#include "TPaveText.h"

#include <filesystem>
#include <map>

std::map<std::string, std::tuple<std::string, std::string, std::vector<double>>>
unit_map(input_data generic_inputs);

fit_objects gen_frames_add_pidcorrected_columns(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::vector<ROOT::RDF::RNode>& data_mc_frames
);

std::vector<ROOT::RDF::RNode*>
apply_sweights(input_data generic_inputs, tmva_objects tmva_info, ROOT::RDF::RNode& dataframe, fit_objects& fitobjs);

void plot_sweighted_distributions(input_data generic_inputs, tmva_objects tmva_info);


#endif
