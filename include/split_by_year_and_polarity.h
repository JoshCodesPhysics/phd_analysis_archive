#ifndef _SPLIT_BY_YEAR_AND_POLARITY
#define _SPLIT_BY_YEAR_AND_POLARITY

#include "input_data.h"
#include "TH2D.h"
#include "TH2Poly.h"
#include "TKDTreeBinning.h"
#include "tmva_objects.h"
#include "TStyle.h"

#include <boost/algorithm/string.hpp>
#include <math.h>


std::vector<std::string> collect_mva_variables(input_data generic_inputs);

std::vector<std::string> collect_mva_and_kinematic_variables(input_data generic_inputs);

void collect_all_ntuple_paths(input_data& generic_inputs, tmva_objects tmva_info);

void split_by_year_and_polarity(input_data generic_inputs, tmva_objects tmva_info);


void collect_split_collated_data(
    input_data& generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::vector<std::string>>& data_properties,
    std::vector<std::vector<std::string>>& combined_data_properties,
    std::vector<std::vector<std::string>>& mc_properties,
    std::vector<std::vector<std::string>>& combined_mc_properties
);

void collate_split_data(input_data generic_inputs, tmva_objects tmva_info);

void refilter_and_process_split_data(input_data generic_inputs, tmva_objects tmva_info);

void split_snapshotted_data_into_fifths(input_data generic_inputs, tmva_objects tmva_info);

void collect_cross_check_data(
    input_data& generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::vector<std::string>>& data_properties,
    std::vector<std::vector<std::string>>& combined_data_properties,
    std::vector<std::vector<std::string>>& mc_properties,
    std::vector<std::vector<std::string>>& combined_mc_properties
);

void refilter_with_indiv_pidk_req_and_process_split_data(input_data generic_inputs, tmva_objects tmva_info);

void refilter_with_mc_reweighted_to_resampled_data(input_data generic_inputs, tmva_objects tmva_info);
#endif