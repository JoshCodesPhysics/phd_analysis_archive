#ifndef _LZERO_ASYMMETRY
#define _LZERO_ASYMMETRY

#include "fstream"
#include "input_data.h"
#include "math.h"
#include "ROOT/RDataFrame.hxx"
#include "tmva_objects.h"
#include "TRandom.h"
#include "TROOT.h"

void count_lzero_hadron_tos_passes(input_data generic_inputs, tmva_objects tmva_info);


void global_tis_asymmetry(input_data generic_inputs, tmva_objects tmva_info);

void global_tos_asymmetry(input_data generic_inputs, tmva_objects tmva_info);

void toy_tis_asymmetry_test(input_data generic_inputs, tmva_objects tmva_info);
#endif