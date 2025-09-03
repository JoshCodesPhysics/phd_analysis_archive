#ifndef _FULL_ACP_MEASUREMENT
#define _FULL_ACP_MEASUREMENT

#include "input_data.h"
#include "ROOT/RDataFrame.hxx"
#include "tmva_objects.h"
#include "TROOT.h"

#include <boost/algorithm/string.hpp>

void blinded_acp_cross_checks(input_data generic_inputs, tmva_objects tmva_info);

#endif