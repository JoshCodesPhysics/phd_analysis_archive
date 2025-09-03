#ifndef _PIDK_SIGNIFICANCE_SCAN
#define _PIDK_SIGNIFICANCE_SCAN

#include "input_data.h"
#include "tmva_objects.h"

#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/replace.hpp>

void cut_pidk_at_fixed_mva(input_data generic_inputs, tmva_objects tmva_info);


void cut_kaon_pidk_at_fixed_mva(input_data generic_inputs, tmva_objects tmva_info);


void cut_kaon_pidk_and_mva(input_data generic_inputs, tmva_objects tmva_info);

void choose_optimal_selection(input_data generic_inputs, tmva_objects tmva_info);

#endif