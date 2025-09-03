#ifndef _TMVA_TRAINING_PLOTS
#define _TMVA_TRAINING_PLOTS

#include "fit_results.h"
#include "input_data.h"
#include "ROOT/RDataFrame.hxx"
#include "TMultiGraph.h"
#include "tmva_objects.h"

#include <filesystem>

void mc_vs_background_training_variables(
    input_data generic_inputs,
    tmva_objects tmva_info,
    TCut signal_cut,
    TCut background_cut
);

void background_rejection_vs_signal_efficiency(
    input_data generic_inputs,
    tmva_objects tmva_info,
    TCut signal_cut,
    TCut background_cut
);

#endif