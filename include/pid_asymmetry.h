#ifndef _PID_ASYMMETRY
#define _PID_ASYMMETRY

#include "input_data.h"
#include "ROOT/RDataFrame.hxx"
#include "tmva_objects.h"
#include "TROOT.h"

#include <boost/algorithm/string.hpp>
#include <iomanip>


std::vector<std::vector<double>> collect_pid_asymmetry_vals(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::vector<std::string>> properties,
    std::vector<std::vector<std::string>> combined_properties,
    bool resampling = false,
    int unique_seed = 0,
    bool single_year_polarity = false,
    bool indiv_pid_req = false,
    int indiv_pid_track = 0,
    std::string gbr_weighting = "gbr_weight"
);

void compute_detector_asymmetry(input_data generic_inputs, tmva_objects tmva_info, bool single_year_polarity = false);

#endif