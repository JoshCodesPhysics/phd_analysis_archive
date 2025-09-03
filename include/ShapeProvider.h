#ifndef _GET_SHAPE
#define _GET_SHAPE

#include "RooAbsPdf.h"
#include "RooFormulaVar.h"
#include "RooRealVar.h"

#include <string>
#include <vector>

RooAbsPdf* getShape(
    const std::string& name,
    RooRealVar& x,
    std::vector<double> cruijff_mean_sigmar_limits,
    std::string unique_name_addon = "",
    double hilldini_sigma_p = 8.84317,
    RooAbsReal* b0_mean = nullptr
);

#endif
