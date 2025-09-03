#ifndef _COLLATE_GANGA_OUTPUT
#define _COLLATE_GANGA_OUTPUT

#include "input_data.h"
#include "ROOT/RDataFrame.hxx"
#include "tmva_objects.h"
#include "TROOT.h"

void collect_subjobs_and_snapshot(input_data generic_inputs, tmva_objects tmva_info);

#endif