#ifndef _SIGNAL_BACKGROUND_YIELD_SYSTEMATIC
#define _SIGNAL_BACKGROUND_YIELD_SYSTEMATIC

#include "input_data.h"
#include "tmva_objects.h"

#include <iostream>
#include <TDecompChol.h>
#include <TMatrixD.h>
#include <TRandom3.h>
#include <TVectorD.h>

struct gaussian_multi_dim
{
    gaussian_multi_dim(const TMatrixD& covariance_matrix, const std::vector<double>& mean);
    std::vector<double> draw_variables() const;

    std::vector<double> _mean = {};
    TMatrixD* _triangular_matrix = nullptr;
};

void fit_mc_obtain_mean_and_covariance_matrix(input_data generic_inputs, tmva_objects tmva_info);

void fit_data_obtain_hilldini_mean_covariance_matrix(input_data generic_inputs, tmva_objects tmva_info);

#endif