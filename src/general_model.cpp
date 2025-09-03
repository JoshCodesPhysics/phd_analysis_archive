#include "general_model.h"

#include "BinnedSPlot.h"
#include "ExtendedCruijff.h"
#include "PullPlots.h"
#include "RooHILLdini.h"
#include "RooHORNSdini.h"
#include "ShapeProvider.h"
#include "utils.h"

general_model::general_model()
{
    // Default constructor for the general model object

    _combinatorial_parameter = new RooRealVar(
        "_combinatorial_parameter",
        "Default constructor combinatorial parameter variable",
        0.01,
        -0.1,
        0.1
    );
    _combinatorial_yield = new RooRealVar(
        "_combinatorial_yield",
        "Default constructor combinatorial yield",
        1e5,
        1,
        1e6
    );
    _combinatorial_background = nullptr;
    _signal_yield = new RooRealVar("_signal_yield", "Default constructor signal yield", 1e5, 1, 1e6);
    _total_model = nullptr;
    _signal_model = nullptr;
    _background_model = nullptr;
    _background_yields = new RooArgList(*_combinatorial_yield);
}

general_model::general_model(input_data generic_inputs, RooRealVar* observable, std::string unique_name_addon)
{
    // Parameterised constructor for the general model object

    double_vectors parameter_values = generic_inputs.get_parameter_values();
    std::vector<double> combinatorial_parameters = parameter_values[1];
    std::vector<int> starting_yields(parameter_values[2].begin(), parameter_values[2].end());

    int sig_yield_initial = starting_yields[0];
    int sig_yield_max = starting_yields[1];
    int back_yield_initial = starting_yields[2];
    int back_yield_max = starting_yields[3];

    _combinatorial_parameter = new RooRealVar(
        ("_combinatorial_parameter" + unique_name_addon).c_str(),
        "Default constructor combinatorial parameter variable",
        combinatorial_parameters[0],
        combinatorial_parameters[1],
        combinatorial_parameters[2]
    );
    _signal_yield = new RooRealVar(
        ("_signal_yield" + unique_name_addon).c_str(),
        "Default constructor signal yield",
        sig_yield_initial,
        1,
        sig_yield_max
    );
    _combinatorial_yield = new RooRealVar(
        ("_combinatorial_yield" + unique_name_addon).c_str(),
        "Default constructor combinatorial yield",
        back_yield_initial,
        1,
        back_yield_max
    );
    // Combinatorial background managed by inheriting classes
    _background_yields = new RooArgList(*_combinatorial_yield);
    _total_model = nullptr;
    _signal_model = nullptr;
    _background_model = nullptr;
}

general_model::general_model(
    input_data generic_inputs,
    shared_parameters shared_params,
    RooRealVar* observable,
    std::string charge,
    std::string unique_name_addon
)
{
    // Parameterised constructor for the general model object when used
    // for the simultaneous B0 fit.

    double_vectors parameter_values = generic_inputs.get_parameter_values();
    std::vector<int> starting_yields(parameter_values[2].begin(), parameter_values[2].end());

    int back_yield_initial = starting_yields[2];
    int back_yield_max = starting_yields[3];

    _combinatorial_parameter = shared_params.get_combinatorial_param();
    _combinatorial_yield = new RooRealVar(
        (charge + "_combinatorial_yield" + unique_name_addon).c_str(),
        "Parameterised constructor combinatorial background yield",
        back_yield_initial,
        1,
        back_yield_max
    );
    // Combinatorial background managed by inheriting classes
    _total_model = nullptr;
    _signal_model = nullptr;
    _background_model = nullptr;
    _signal_yield = nullptr;
    _background_yields = new RooArgList(*_combinatorial_yield);
}

RooAddPdf* general_model::get_total_model()
{
    return _total_model;
}

RooAddPdf* general_model::get_signal_model()
{
    return _signal_model;
}

RooAddPdf* general_model::get_background_model()
{
    return _background_model;
}

RooAbsArg* general_model::get_signal_yield()
{
    return _signal_yield;
}

RooArgList* general_model::get_background_yields()
{
    return _background_yields;
}

RooExponential* general_model::get_combinatorial_background()
{
    return _combinatorial_background;
}

RooFitResult* general_model::fit_to_hist(input_data generic_inputs, RooDataHist* roo_data_hist)
{
    // Fit the total model pdf to the data in the RooDataHist

    int verbose_print = generic_inputs.get_verbose_print();

    // Stopwatch variable
    TStopwatch time_to_fit;

    if (verbose_print > -1)
    {
        std::cout << "Beginning fitting procedure...\n";
    }

    else
    {
        RooMsgService::instance().setGlobalKillBelow(RooFit::WARNING);
    }

    time_to_fit.Start();

    RooAbsReal* nll = _total_model->createNLL(*roo_data_hist);
    RooMinimizer m(*nll);
    m.minimize("Minuit2", "Migrad");
    m.hesse();
    RooFitResult* fit_result = m.save();

    time_to_fit.Stop();

    if (verbose_print > -1)
    {
        std::cout << "Fit complete. Time taken: \n";
        time_to_fit.Print();
    }
    fit_result->correlationMatrix().Print("v");

    return fit_result;
}
