#include "full_acp_measurement.h"

#include "kinematic_cross_checks.h"
#include "pid_asymmetry.h"
#include "simultaneous_objects.h"
#include "split_by_year_and_polarity.h"

void blinded_acp_cross_checks(input_data generic_inputs, tmva_objects tmva_info)
{
    // Generate acp for Run I (both polarities),
    // Run II (both polarities) and Run I + Run II (one polarity at a time)
    // and then all data

    compute_detector_asymmetry(generic_inputs, tmva_info, true);
}