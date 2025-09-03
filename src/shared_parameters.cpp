#include "shared_parameters.h"

#include "BinnedSPlot.h"
#include "ExtendedCruijff.h"
#include "PullPlots.h"
#include "RooHILLdini.h"
#include "RooHORNSdini.h"
#include "ShapeProvider.h"
#include "utils.h"

// #include "meson_models.h"

shared_parameters::shared_parameters()
{
    // Default constructor for shared parameters class

    _acp_b0 = new RooRealVar("_acp_b0", "A_{\\text{raw}}(B^0)", 0.0, -0.1, 0.1);
    _acp_bs = new RooRealVar("_acp_bs", "A_{\\text{raw}}(B^0_s)", 0.0, -0.1, 0.1);
    _combinatorial_parameter = new RooRealVar(
        "_combinatorial_parameter",
        "Combinatorial parameter variable",
        0.01,
        -0.1,
        0.1
    );
    _b0_extended_cruijff_yield = new RooRealVar(
        "_b0_cruijff_yield",
        "Yield for the B0 signal shared between positive and negative pdfs",
        10000,
        1,
        100000
    );
    // From PDG
    double b0todsd_branching_ratio = 7.2 * 1e-3;
    double b0todsd_branching_ratio_error = 0.8 * 1e-3;
    double bstodsd_branching_ratio = 2.8 * 1e-4;
    double bstodsd_branching_ratio_error = 0.5 * 1e-4;
    double bsb0_ratio = bstodsd_branching_ratio / b0todsd_branching_ratio;
    double bsb0_ratio_error = bsb0_ratio
                              * std::sqrt(
                                  std::pow(b0todsd_branching_ratio_error / b0todsd_branching_ratio, 2)
                                  + std::pow(bstodsd_branching_ratio_error / bstodsd_branching_ratio, 2)
                              );

    RooRealVar* bsb0_branching_ratio = new RooRealVar(
        "bsb0_branching_ratio",
        "Ratio of Bs and B0 branching ratios",
        bsb0_ratio
    );
    bsb0_branching_ratio->setError(bsb0_ratio_error);


    _bs_extended_cruijff_yield = new RooRealVar(
        "_bs_cruijff_yield",
        "Yield for the Bs signal shared between positive and negative pdfs",
        1000,
        1,
        100000
    );
}

// shared_parameters::shared_parameters(const shared_parameters& shared) {
// 	// Deep copy constructor

// 	_acp_b0 = new RooRealVar(*shared._acp_b0);
// 	_acp_bs = new RooRealVar(*shared._acp_bs);
// 	_blinded_acp_b0 = new RooUnblindPrecision(*shared._blinded_acp_b0);
// 	_blinded_acp_bs = new RooUnblindPrecision(*shared._blinded_acp_bs);
// 	_combinatorial_parameter =
// 	new RooRealVar(*shared._combinatorial_parameter);
// 	_b0_extended_cruijff_yield =
// 	new RooRealVar(*shared._b0_extended_cruijff_yield);
// 	_bs_extended_cruijff_yield =
// 	new RooRealVar(*shared._bs_extended_cruijff_yield);
// 	RooArgSet* b0_params =
// 	shared._b0_extended_cruijff_signal->getParameters();
// 	RooArgSet* bs_params =
// 	shared._bs_extended_cruijff_signal->getParameters();

// 	_b0_extended_cruijff_signal =
// 	getShape("B0{D(s)+,D-}", *observable, cruijff_mean_sigmar_limits,
// 	unique_name_addon);
// 	_bs_extended_cruijff_signal =
// 	getShape("B(s)0{D(s)+,D-}", *observable, cruijff_mean_sigmar_limits,
// 	unique_name_addon);

// 	RooArgSet* original_b0_params = _b0_extended_cruijff_signal->getParameters();

// 	_b0_extended_cruijff_signal =
// 	_bs_extended_cruijff_signal =
// 	new RooAbsPdf(*shared._bs_extended_cruijff_signal);
// }


// shared_parameters shared_parameters::operator=(const shared_parameters& shared) {
// 	// Assignment operator

// 	_acp_b0 = shared._acp_b0;
// 	_acp_bs = shared._acp_bs;
// 	_combinatorial_parameter = shared._combinatorial_parameter;
// 	_b0_extended_cruijff_yield =
// 	shared._b0_extended_cruijff_yield;
// 	_bs_extended_cruijff_yield =
// 	shared._bs_extended_cruijff_yield;
// 	_b0_extended_cruijff_signal = shared._b0_extended_cruijff_signal;
// 	_bs_extended_cruijff_signal = shared._bs_extended_cruijff_signal;
// 	return *this;
// }


shared_parameters::shared_parameters(input_data generic_inputs, RooRealVar* observable, std::string unique_name_addon)
{
    // Parameterised constructor for shared parameters class

    double_vectors parameter_values = generic_inputs.get_parameter_values();
    std::vector<int> starting_yields(parameter_values[2].begin(), parameter_values[2].end());

    double acp_min = parameter_values[0][0];
    double acp_max = parameter_values[0][1];

    std::vector<double> cruijff_mean_sigmar_limits = parameter_values[7];

    _acp_b0 = new RooRealVar(("_acp_b0" + unique_name_addon).c_str(), "A_{\\text{raw}}(B^0)", 0.0, acp_min, acp_max);
    _acp_bs = new RooRealVar(
        ("_acp_bs" + unique_name_addon).c_str(),
        "A_{\\text{raw}}(B^0_{\\text{s}})",
        0.0,
        acp_min,
        acp_max
    );

    _combinatorial_parameter = new RooRealVar(
        ("_combinatorial_parameter" + unique_name_addon).c_str(),
        "Combinatorial parameter variable",
        parameter_values[1][0],
        parameter_values[1][1],
        parameter_values[1][2]
    );

    _b0_extended_cruijff_signal = getShape(
        "B0{D(s)+,D-}",
        *observable,
        cruijff_mean_sigmar_limits,
        unique_name_addon
    );

    auto b0_signal_parameters = utils::getVariables(_b0_extended_cruijff_signal);

    _bs_extended_cruijff_signal = getShape(
        "B(s)0{D(s)+,D-}",
        *observable,
        cruijff_mean_sigmar_limits,
        unique_name_addon,
        8.84317,
        b0_signal_parameters["b0_mean"]
    );
    _b0_extended_cruijff_yield = new RooRealVar(
        ("_b0_cruijff_yield" + unique_name_addon).c_str(),
        "Yield for the B0 signal shared between positive and negative pdfs",
        starting_yields[0],
        1,
        starting_yields[1]
    );

    // From PDG
    /*
    double b0todsd_branching_ratio = 7.2 * 1e-3;
    double b0todsd_branching_ratio_error = 0.8 * 1e-3;
    double bstodsd_branching_ratio = 2.8 * 1e-4;
    double bstodsd_branching_ratio_error = 0.5 * 1e-4;
    // 13 TeV value
    double fs_over_fd = 0.254;
    double fs_over_fd_error = 0.008;
    double bsb0_ratio = bstodsd_branching_ratio / b0todsd_branching_ratio;
    double bsb0_ratio_error = bsb0_ratio * std::sqrt(std::pow(
    b0todsd_branching_ratio_error / b0todsd_branching_ratio, 2)
    + std::pow(bstodsd_branching_ratio_error / bstodsd_branching_ratio, 2));
    double fs_over_fd_bsb0_ratio = fs_over_fd * bsb0_ratio;
    double fs_over_fd_bsb0_ratio_error = fs_over_fd_bsb0_ratio
    * std::sqrt(std::pow(fs_over_fd_error / fs_over_fd, 2)
    + std::pow(bsb0_ratio_error / bsb0_ratio, 2));

    RooRealVar* fs_over_fd_bsb0_branching_ratio =
    new RooRealVar(("fs_over_fd_bsb0_branching_ratio" + unique_name_addon).c_str(),
    "Ratio of Bs and B0 branching ratios multiplied by fs/fd", fs_over_fd_bsb0_ratio);
    fs_over_fd_bsb0_branching_ratio->setError(fs_over_fd_bsb0_ratio_error);
    */

    // _bs_extended_cruijff_yield =
    // new RooFormulaVar(("bs_cruijff_yield" + unique_name_addon).c_str(),
    // "@0 * @1", RooArgList(*_b0_extended_cruijff_yield,
    // *fs_over_fd_bsb0_branching_ratio));
    _bs_extended_cruijff_yield = new RooRealVar(
        ("_bs_cruijff_yield" + unique_name_addon).c_str(),
        "Yield for the Bs signal shared between positive and negative pdfs",
        starting_yields[2],
        1,
        starting_yields[3]
    );
}

RooRealVar* shared_parameters::get_acp(bool b0_or_bs)
{
    return b0_or_bs ? _acp_b0 : _acp_bs;
}

RooRealVar* shared_parameters::get_combinatorial_param()
{
    return _combinatorial_parameter;
}

RooRealVar* shared_parameters::get_b0_yield_param()
{
    return _b0_extended_cruijff_yield;
}

RooRealVar* shared_parameters::get_bs_yield_param()
{
    return _bs_extended_cruijff_yield;
}

// RooRealVar* shared_parameters::get_bs_yield_param() {
// 	return _bs_extended_cruijff_yield;
// }

RooAbsPdf* shared_parameters::get_signal(bool b0_or_bs)
{
    return b0_or_bs ? _b0_extended_cruijff_signal : _bs_extended_cruijff_signal;
}
