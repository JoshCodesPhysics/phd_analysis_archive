#ifndef _KINEMATIC_CROSS_CHECKS
#define _KINEMATIC_CROSS_CHECKS

#include "input_data.h"
#include "tmva_objects.h"
#include "TPaveText.h"

#include <bits/stdc++.h>
#include <boost/algorithm/string.hpp>

std::vector<std::vector<double>> collect_kpi_asymmetry_vals(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::vector<std::string>> properties,
    std::vector<std::vector<std::string>> combined_properties,
    bool mc_or_data_collection,
    int& num_missing_files,
    bool resample = false,
    int unique_seed = 0,
    bool single_year_polarity = false,
    std::string gbr_weighting = "gbr_weight"
);

void collect_and_process_araw_adet_results(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::vector<std::string>> properties,
    std::vector<std::vector<std::string>> combined_properties,
    std::vector<std::string> all_paths,
    bool mc_or_data_collection,
    int divisor,
    int num_polarities,
    int num_years,
    int num_variables,
    int num_tracks,
    int num_scales,
    bool single_year_polarity = false
);

void araw_minus_adet(input_data generic_inputs, tmva_objects tmva_info);

void plot_results_and_statistics(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::vector<double>> cross_check_inputs,
    std::vector<std::string> bin_labels,
    std::vector<std::vector<std::string>> chi2_properties,
    std::string title,
    std::string filesafe_title,
    int num_measurements
);
#endif