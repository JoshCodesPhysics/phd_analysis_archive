#include "meson_models.h"

#include "BinnedSPlot.h"
#include "ExtendedCruijff.h"
#include "general_model.h"
#include "PullPlots.h"
#include "RooHILLdini.h"
#include "RooHORNSdini.h"
#include "ShapeProvider.h"
#include "sweight_fit.h"
#include "utils.h"

dmeson_model::dmeson_model()
    : general_model()
{
    // Default constructor for dmeson model object

    _signal_yield = new RooRealVar("_signal_yield", "Default yield for double Gaussian", 1e5, 1, 1e6);
    _mean0 = new RooRealVar("_mean0", "Default mean for first Gaussian", 1984.0, 1944.0, 1994.0);
    _sigma0 = new RooRealVar("_sigma0", "Default sigma for first Gaussian", 6.5, 5.0, 21.0);
    _mean1 = new RooRealVar("_mean1", "Default mean for second Gaussian", 1980.0, 1944.0, 1994.0);
    _sigma1 = new RooRealVar("_sigma1", "Default sigma for second Gaussian", 7.5, 5, 21);
    _gaussian0_frac = new RooRealVar("gaussian_fraction", "Fraction determining strength of gaussian 0", 0.7, 0., 1.);
    _gaussian0 = nullptr;
    _gaussian1 = nullptr;
    _combined_sig_pdf = nullptr;
    _sig_plus_back_pdf = nullptr;
    // D meson background source vector is already generated correctly by
    // both general model constructors so no modification is necessary.
}

dmeson_model::dmeson_model(input_data generic_inputs, RooRealVar* observable, std::string unique_name_addon)
    : general_model(generic_inputs, observable, unique_name_addon)
{
    // Parameterised constructor for dmeson model object

    // Input parameters (0 is acp params, 1 is combinatorial params,
    // 2 is starting yields, 3-6 are gaussian params - mean0, sigma0, mean1,
    // sigma1)
    double_vectors parameter_values = generic_inputs.get_parameter_values();

    std::vector<double> combinatorial_parameters = parameter_values[1];
    std::vector<int> starting_yields(parameter_values[2].begin(), parameter_values[2].end());
    double_vectors gaussian0_parameter_vector = {parameter_values[3], parameter_values[4]};
    double_vectors gaussian1_parameter_vector = {parameter_values[5], parameter_values[6]};

    bool mc_or_rd = generic_inputs.get_mc_or_rd();

    // Parameters for first Gaussian
    _sigma0 = new RooRealVar(
        ("sigma0" + unique_name_addon).c_str(),
        "Standard Deviation of First Gaussian",
        gaussian0_parameter_vector[0][0],
        gaussian0_parameter_vector[0][1],
        gaussian0_parameter_vector[0][2]
    );

    _mean0 = new RooRealVar(
        ("mean0" + unique_name_addon).c_str(),
        "Mean of First Gaussian",
        gaussian0_parameter_vector[1][0],
        gaussian0_parameter_vector[1][1],
        gaussian0_parameter_vector[1][2]
    );

    // Generating first Gaussian
    _gaussian0 = new RooGaussian(
        ("gaussian0" + unique_name_addon).c_str(),
        "First Gaussian",
        *observable,
        *_mean0,
        *_sigma0
    );

    // Parameters for second Gaussian
    _sigma1 = new RooRealVar(
        ("sigma1" + unique_name_addon).c_str(),
        "Standard Deviation of Second Gaussian",
        gaussian1_parameter_vector[0][0],
        gaussian1_parameter_vector[0][1],
        gaussian1_parameter_vector[0][2]
    );

    _mean1 = new RooRealVar(
        ("mean1" + unique_name_addon).c_str(),
        "Mean of Second Gaussian",
        gaussian1_parameter_vector[1][0],
        gaussian1_parameter_vector[1][1],
        gaussian1_parameter_vector[1][2]
    );

    // Generating second Gaussian
    _gaussian1 = new RooGaussian(
        ("gaussian1" + unique_name_addon).c_str(),
        "Second Gaussian",
        *observable,
        *_mean1,
        *_sigma1
    );

    // Gaussian fraction multiplier to be used in the combined signal
    _gaussian0_frac = new RooRealVar(
        ("gaussian_fraction" + unique_name_addon).c_str(),
        "Fraction determining strength of gaussian 0",
        0.7,
        0.,
        1.
    );

    // Generating exponential background (not used in simulation fit)
    _combinatorial_background = new RooExponential(
        ("combinatorial_background" + unique_name_addon).c_str(),
        "The combinatorial exponential background.",
        *observable,
        *_combinatorial_parameter
    );

    // ---------------------- Total signal models ------------------------

    // Sum Gaussian components into composite signal PDF
    _combined_sig_pdf = new RooAddPdf(
        ("combined_sig_pdf" + unique_name_addon).c_str(),
        "Combined Gaussian signals",
        RooArgList(*_gaussian0, *_gaussian1),
        RooArgList(*_gaussian0_frac)
    );

    int sig_yield_initial = starting_yields[0];
    int sig_yield_max = starting_yields[1];
    int back_yield_initial = starting_yields[2];
    int back_yield_max = starting_yields[3];

    // Generating number of signal vs. number of background events for hist
    _signal_yield = new RooRealVar(
        ("sig_yield" + unique_name_addon).c_str(),
        "Number of signal events",
        sig_yield_initial,
        1,
        sig_yield_max
    );
    _combinatorial_yield = new RooRealVar(
        ("back_yield" + unique_name_addon).c_str(),
        "Number of background events",
        back_yield_initial,
        1,
        back_yield_max
    );

    _signal_model = new RooAddPdf(
        ("signal_model" + unique_name_addon).c_str(),
        "Full signal model",
        *_combined_sig_pdf,
        *_signal_yield
    );
    _background_model = new RooAddPdf(
        ("background_model" + unique_name_addon).c_str(),
        "Full background model",
        *_combinatorial_background,
        *_combinatorial_yield
    );

    // Combining signal and background (for real data plot) into PDF
    _sig_plus_back_pdf = new RooAddPdf(
        ("sig_plus_back_pdf" + unique_name_addon).c_str(),
        "Gaussian Sum plus the RD Background",
        RooArgList(*_combined_sig_pdf, *_combinatorial_background),
        RooArgList(*_signal_yield, *_combinatorial_yield)
    );

    // Return pointer to MC total model or RD total model
    if (mc_or_rd)
    {
        _total_model = _signal_model;
    }

    else
    {
        _total_model = _sig_plus_back_pdf;
    }
}

void dmeson_model::delete_model()
{
    // Destructor for bmeson model object

    delete _sigma0;
    delete _mean0;
    delete _sigma1;
    delete _mean1;
    delete _gaussian0_frac;
    delete _gaussian0;
    delete _gaussian1;
    delete _combined_sig_pdf;
    delete _sig_plus_back_pdf;
    delete _total_model;
    delete _signal_model;
    delete _background_model;
    delete _combinatorial_parameter;
    delete _combinatorial_yield;
    delete _combinatorial_background;
}

RooGaussian* dmeson_model::get_gaussian(bool first_or_second)
{
    if (first_or_second)
    {
        return _gaussian0;
    }
    else
    {
        return _gaussian1;
    }
}

bmeson_model::bmeson_model()
    : general_model()
{
    // Default constructor for bmeson model object

    _signal_yield = new RooRealVar("_b0_cruijff_yield", "Default yield for signal cruijff", 1e5, 1, 1e6);
    _excluded_cruijff_yield = new RooRealVar(
        "_excluded_cruijff_yield",
        "Default yield for non signal cruijff",
        1e5,
        1,
        1e6
    );
    _b0_hilldini_yield = new RooRealVar("_b0_hilldini_yield", "Default yield for b0 hilldini", 1e5, 1, 1e6);
    // After these pushbacks the bmeson_model _background_yields vector
    // will contain the combinatorial, bs and b0 hilldini yields.
    _background_yields->add(*_excluded_cruijff_yield);
    _background_yields->add(*_b0_hilldini_yield);
    _signal_model = nullptr;
    _background_model = nullptr;
    _b0_acp_signal_yield = nullptr;
    _bs_acp_signal_yield = nullptr;
    _acp_b0 = nullptr;
    _acp_bs = nullptr;
    _b0_extended_cruijff_signal = nullptr;
    _b0_extended_cruijff_yield = nullptr;
    _bs_extended_cruijff_signal = nullptr;
    _bs_extended_cruijff_yield = nullptr;
    _combinatorial_background = nullptr;
    _b0_hilldini_background = nullptr;
}

bmeson_model::bmeson_model(
    input_data generic_inputs,
    RooRealVar* observable,
    std::string unique_name_addon,
    bool charmless_background_fit
)
    : general_model(generic_inputs, observable, unique_name_addon)
{
    // Parameterised constructor for bmeson model object which generates it's
    // own combinatorial parameter and signal pdf.

    double_vectors parameter_values = generic_inputs.get_parameter_values();

    std::vector<double> combinatorial_parameters = parameter_values[1];
    std::vector<int> starting_yields(parameter_values[2].begin(), parameter_values[2].end());
    // double_vectors gaussian0_parameter_vector =
    // {parameter_values[3], parameter_values[4]};
    // double_vectors gaussian1_parameter_vector =
    // {parameter_values[5], parameter_values[6]};
    std::vector<double> cruijff_mean_sigmar_limits = parameter_values[7];


    bool mc_or_rd = generic_inputs.get_mc_or_rd();
    bool b0_or_bs_signal = generic_inputs.get_b0_or_bs();

    int sig_yield_initial = starting_yields[0];
    int sig_yield_max = starting_yields[1];
    int back_yield_initial = starting_yields[2];
    int back_yield_max = starting_yields[3];

    _b0_extended_cruijff_signal = getShape(
        "B0{D(s)+,D-}",
        *observable,
        cruijff_mean_sigmar_limits,
        unique_name_addon
    );


    auto b0_signal_parameters = utils::getVariables(_b0_extended_cruijff_signal);

    for (auto& [key, value] : b0_signal_parameters)
    {
        // std::cout << "B0 Key: " << key << "\n";
        // Keep all parameters free if MC fit. Else, free mean and sigmaR
        if ((((key != ("b0_mean" + unique_name_addon).c_str())
              && (key != ("b0_sigmaR" + unique_name_addon).c_str())
              && (key != ("b0_sigmaLR" + unique_name_addon).c_str()))
             || ((key == "b0_mean" + unique_name_addon) && charmless_background_fit))
            && !mc_or_rd)
        {
            // std::cout << "Setting this key constant\n";
            // value->setConstant(true);
        }
    }

    _b0_extended_cruijff_yield = new RooRealVar(
        ("b0_cruijff_yield" + unique_name_addon).c_str(),
        "Number of b0 cruijff signal events (main signal)",
        sig_yield_initial,
        1,
        sig_yield_max
    );

    _bs_extended_cruijff_signal = getShape(
        "B(s)0{D(s)+,D-}",
        *observable,
        cruijff_mean_sigmar_limits,
        unique_name_addon,
        8.84317,
        b0_signal_parameters[("b0_mean" + unique_name_addon).c_str()]
    );

    auto bs_signal_parameters = utils::getVariables(_bs_extended_cruijff_signal);

    for (auto& [key, value] : bs_signal_parameters)
    {
        // std::cout << "Bs Key: " << key << "\n";
        // Keep all parameters free if MC fit. Else, free mean and sigmaR for data
        if ((((key != ("bs_mean" + unique_name_addon).c_str())
              && (key != ("bs_sigmaR" + unique_name_addon).c_str())
              && (key != ("bs_sigmaLR" + unique_name_addon).c_str()))
             || ((key == "b0_mean" + unique_name_addon) && charmless_background_fit))
            && !mc_or_rd)
        {
            // std::cout << "Setting this key constant\n";
            // value->setConstant(true);
        }
    }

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
        ("bs_extended_cruijff_yield" + unique_name_addon).c_str(),
        "Number of bs cruijff signal events",
        sig_yield_initial,
        1,
        sig_yield_max
    );

    // Not needed for non-simultaneous model
    _b0_acp_signal_yield = _bs_acp_signal_yield = nullptr;

    _combinatorial_background = new RooExponential(
        ("combinatorial_background" + unique_name_addon).c_str(),
        "Exponential background for combinatorial sources",
        *observable,
        *_combinatorial_parameter
    );

    _b0_hilldini_background = getShape(
        "B0{D(s)*+{gamma0,D(s)+},D-}",
        *observable,
        cruijff_mean_sigmar_limits,
        unique_name_addon
    );

    _b0_hilldini_yield = new RooRealVar(
        ("b0_hilldini_yield" + unique_name_addon).c_str(),
        "Yield for B0 hilldini background",
        back_yield_initial,
        1,
        back_yield_max
    );

    // B0 is signal and Bs is ignored in yield calculations
    if (b0_or_bs_signal)
    {
        _signal_model = new RooAddPdf(
            ("signal_model" + unique_name_addon).c_str(),
            "Full signal model",
            *_b0_extended_cruijff_signal,
            *_b0_extended_cruijff_yield
        );
        _signal_yield = _b0_extended_cruijff_yield;
        _background_model = new RooAddPdf(
            ("background_model" + unique_name_addon).c_str(),
            "Full background model",
            RooArgList(*_b0_hilldini_background, *_combinatorial_background),
            RooArgList(*_b0_hilldini_yield, *_combinatorial_yield)
        );
        _excluded_cruijff_yield = _bs_extended_cruijff_yield;
        // Bs is signal and B0 is ignored in yield calculations
    }
    else
    {
        _signal_model = new RooAddPdf(
            ("signal_model" + unique_name_addon).c_str(),
            "Full signal model",
            *_bs_extended_cruijff_signal,
            *_bs_extended_cruijff_yield
        );
        _signal_yield = _bs_extended_cruijff_yield;
        _background_model = new RooAddPdf(
            ("background_model" + unique_name_addon).c_str(),
            "Full background model",
            RooArgList(*_b0_hilldini_background, *_combinatorial_background),
            RooArgList(*_b0_hilldini_yield, *_combinatorial_yield)
        );
        _excluded_cruijff_yield = _b0_extended_cruijff_yield;
    }

    // Combinatorial already added in general_model constructor.
    _background_yields->add(*_b0_hilldini_yield);


    if (mc_or_rd)
    {
        // MC contains B0 only
        _total_model = new RooAddPdf(
            ("b0_cruijff_signal" + unique_name_addon).c_str(),
            "B0 cruijff signal only since MC has no background or Bs",
            *_b0_extended_cruijff_signal,
            *_b0_extended_cruijff_yield
        );
    }
    else
    {
        if (charmless_background_fit)
        {
            _total_model = new RooAddPdf(
                ("double_cruijff_b0orbs_combinatorial" + unique_name_addon).c_str(),
                "Extended Cruijffs for B0 and Bs -> DsD- plus "
                "combinatorial background sources",
                RooArgList(*_b0_extended_cruijff_signal, *_bs_extended_cruijff_signal, *_combinatorial_background),
                RooArgList(*_b0_extended_cruijff_yield, *_bs_extended_cruijff_yield, *_combinatorial_yield)
            );
        }
        else
        {
            _total_model = new RooAddPdf(
                ("double_cruijff_b0orbs_hilldini_combinatorial" + unique_name_addon).c_str(),
                "Extended Cruijffs for B0 and Bs -> DsD- plus B0 hilldini "
                "and combinatorial background sources",
                RooArgList(
                    *_b0_extended_cruijff_signal,
                    *_bs_extended_cruijff_signal,
                    *_combinatorial_background,
                    *_b0_hilldini_background
                ),
                RooArgList(
                    *_b0_extended_cruijff_yield,
                    *_bs_extended_cruijff_yield,
                    *_combinatorial_yield,
                    *_b0_hilldini_yield
                )
            );
        }
    }
}

bmeson_model::bmeson_model(
    input_data generic_inputs,
    RooRealVar* observable,
    shared_parameters shared_params,
    std::string p3_charge,
    std::string unique_name_addon,
    double hilldini_sigma_p
)
    : general_model(generic_inputs, shared_params, observable, p3_charge, unique_name_addon)
{
    // Parameterised constructor for bmeson model object which takes the
    // the combinatorial parameter, A_CP parameters and signal pdf as
    // arguments, as well as a charge modifier for the yield RooRealVar names.

    bool mc_or_rd = generic_inputs.get_mc_or_rd();
    bool b0_or_bs_signal = generic_inputs.get_b0_or_bs();
    double_vectors parameter_values = generic_inputs.get_parameter_values();

    // If p3_charge string == "positive" then p3_charge_check is true
    // If not then it is false (say if "negative" is entered).
    bool p3_charge_check = p3_charge.compare("positive") == 0;
    // Negative sign in yield formula when modelling B0 and Bsbar, positive
    // sign in yield formula when modelling B0bar and Bs
    std::string b0_sign = p3_charge_check ? "-" : "+";
    std::string bs_sign = p3_charge_check ? "+" : "-";
    std::string b0_yield_name = p3_charge_check ? "B0{Ds+,D-}" : "B0bar{Ds-,D+}";
    std::string bs_yield_name = p3_charge_check ? "Bs0bar{Ds+,D-}" : "Bs0{Ds-,D+}";
    p3_charge += "_p3_";

    // Sharing pre-fit yields, signal pdfs, combinatorial parameters
    // and A_CPs
    std::vector<int> starting_yields(parameter_values[2].begin(), parameter_values[2].end());
    std::vector<double> cruijff_mean_sigmar_limits = parameter_values[7];

    _b0_extended_cruijff_signal = shared_params.get_signal(true);
    _bs_extended_cruijff_signal = shared_params.get_signal(false);
    _combinatorial_parameter = shared_params.get_combinatorial_param();

    _acp_b0 = shared_params.get_acp(true);
    _acp_bs = shared_params.get_acp(false);

    int back_yield_initial = starting_yields[2];
    int back_yield_max = starting_yields[3];

    // This shape comes from shared params:
    // RooAbsPdf* b0_extended_cruijff_signal =
    // getShape("B0{D(s)+,D-}", *observable);

    auto b0_signal_parameters = utils::getVariables(_b0_extended_cruijff_signal);

    // Freeing the mean and sigmaR for B0 Cruijff
    for (auto& [key, value] : b0_signal_parameters)
    {
        if (!(key == ("b0_mean" + unique_name_addon).c_str())
            && !(key == ("b0_sigmaR" + unique_name_addon).c_str())
            // && !(key == ("b0_sigmaLR" + unique_name_addon).c_str())
            && !mc_or_rd)
        {
            // value->setConstant(true);
        }
    }

    _b0_extended_cruijff_yield = shared_params.get_b0_yield_param();

    _b0_acp_signal_yield = new RooFormulaVar(
        b0_yield_name.c_str(),
        ("0.5 * @0 * (1 " + b0_sign + " @1)").c_str(),
        RooArgList(*_b0_extended_cruijff_yield, *_acp_b0)
    );

    // This comes from shared params
    // RooAbsPdf* bs_extended_cruijff_signal =
    // getShape("B(s)0{D(s)+,D-}", *observable);

    auto bs_signal_parameters = utils::getVariables(_bs_extended_cruijff_signal);

    // Freeing the b0 cruiff mean (bs mean dependent on b0) and sigmaR
    for (auto& [key, value] : bs_signal_parameters)
    {
        if (!(key == ("b0_mean" + unique_name_addon).c_str())
            && !(key == ("bs_sigmaR" + unique_name_addon).c_str())
            // && !(key == ("b0_sigmaLR" + unique_name_addon).c_str())
        )
        {
            // value->setConstant(true);
        }
    }

    _bs_extended_cruijff_yield = shared_params.get_bs_yield_param();

    _bs_acp_signal_yield = new RooFormulaVar(
        bs_yield_name.c_str(),
        ("0.5 * @0 * (1 " + bs_sign + " @1)").c_str(),
        RooArgList(*_bs_extended_cruijff_yield, *_acp_bs)
    );

    // B0 is signal; Bs is excluded in yield calculations
    if (b0_or_bs_signal)
    {
        _signal_yield = _b0_extended_cruijff_yield;
        _excluded_cruijff_yield = _bs_extended_cruijff_yield;
        // Opposite
    }
    else
    {
        _signal_yield = _bs_extended_cruijff_yield;
        _excluded_cruijff_yield = _b0_extended_cruijff_yield;
    }

    _combinatorial_background = new RooExponential(
        ("combinatorial_background" + unique_name_addon).c_str(),
        "Exponential background for combinatorial sources",
        *observable,
        *_combinatorial_parameter
    );

    _b0_hilldini_background = getShape(
        "B0{D(s)*+{gamma0,D(s)+},D-}",
        *observable,
        cruijff_mean_sigmar_limits,
        unique_name_addon,
        hilldini_sigma_p
    );

    // auto hilldini_parameters =
    // utils::getVariables(_bs_extended_cruijff_signal);

    // for (auto& [key, value]: hilldini_parameters) {

    _b0_hilldini_yield = new RooRealVar(
        (p3_charge + "b0_hilldini_yield" + unique_name_addon).c_str(),
        "Yield for B0 hilldini background",
        back_yield_initial,
        1,
        back_yield_max
    );

    // Combinatorial already included
    _background_yields->add(*_b0_hilldini_yield);

    if (mc_or_rd)
    {
        _total_model = new RooAddPdf(
            (p3_charge + "cruijff_signal" + unique_name_addon).c_str(),
            "B0 Cruijff signal only since MC has no background or Bs",
            *_b0_extended_cruijff_signal,
            *_b0_acp_signal_yield
        );
    }
    else
    {
        _total_model = new RooAddPdf(
            (p3_charge + "double_cruijff_b0_hilldini_combinatorial" + unique_name_addon).c_str(),
            "Extended Cruijffs for B0 and Bs -> DsD- plus B0 hilldini "
            "and combinatorial background sources",
            RooArgList(
                *_b0_extended_cruijff_signal,
                *_bs_extended_cruijff_signal,
                *_combinatorial_background,
                *_b0_hilldini_background
            ),
            RooArgList(*_b0_acp_signal_yield, *_bs_acp_signal_yield, *_combinatorial_yield, *_b0_hilldini_yield)
        );
    }
}

RooAbsPdf* bmeson_model::get_cruijff(bool b0_or_bs_cruijff)
{
    return b0_or_bs_cruijff ? _b0_extended_cruijff_signal : _bs_extended_cruijff_signal;
}

RooAbsArg* bmeson_model::get_b0_cruijff_yield()
{
    return _b0_extended_cruijff_yield;
}

RooAbsArg* bmeson_model::get_bs_cruijff_yield()
{
    return _bs_extended_cruijff_yield;
}

// RooRealVar* bmeson_model::get_bs_cruijff_yield() {
// 	return _bs_extended_cruijff_yield;
// }

RooAbsPdf* bmeson_model::get_b0_hilldini()
{
    return _b0_hilldini_background;
}

void bmeson_model::delete_model()
{
    // Manual destructor for bmeson model object

    delete _b0_acp_signal_yield;
    delete _bs_acp_signal_yield;
    delete _b0_extended_cruijff_signal;
    delete _b0_extended_cruijff_yield;
    delete _bs_extended_cruijff_signal;
    delete _bs_extended_cruijff_yield;
    delete _b0_hilldini_background;
    delete _total_model;
    delete _signal_model;
    delete _background_model;
    delete _combinatorial_parameter;
    delete _combinatorial_yield;
    delete _combinatorial_background;

    if (_b0_hilldini_yield != nullptr)
    {
        delete _b0_hilldini_yield;
    }

    // These cause segfaults
    if (_acp_b0 != nullptr)
    {
        // delete _acp_b0;
    }
    if (_acp_bs != nullptr)
    {
        // delete _acp_bs;
    }
    if (_excluded_cruijff_yield != nullptr)
    {
        // delete _excluded_cruijff_yield;
    }
}

void bmeson_model::print_formula_yield(input_data generic_inputs)
{
    // Print the info for the _b{0,s}_acp_yield member data

	if (generic_inputs.get_b0_or_bs())
	{
	    std::cout << "Yield for ";
	    _b0_acp_signal_yield->printName(std::cout);
	    std::cout << ":\n";
	    _b0_acp_signal_yield->printValue(std::cout);
	    std::cout << "\n";
	}
	else
	{
	    std::cout << "Yield for ";
	    _bs_acp_signal_yield->printName(std::cout);
	    std::cout << ":\n";
	    _bs_acp_signal_yield->printValue(std::cout);
	    std::cout << "\n";
	}
}
