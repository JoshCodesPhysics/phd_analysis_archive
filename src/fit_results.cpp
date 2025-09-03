#include "fit_results.h"

#include "BinnedSPlot.h"
#include "ExtendedCruijff.h"
#include "general_model.h"
#include "input_data.h"
#include "meson_models.h"
#include "PullPlots.h"
#include "RooHILLdini.h"
#include "RooHORNSdini.h"
#include "ShapeProvider.h"
#include "utils.h"

void fit_objects::calc_chisquared()
{
    // Calculate chi2 from histogram, observable and fitted model

    RooRealVar* observable = dynamic_cast<RooRealVar*>(_observable_and_yields->at(0));
    int number_of_bins = observable->getBins();

    RooPlot* frame = observable->frame(RooFit::Title("Placeholder frame"), RooFit::Bins(number_of_bins));
    _roo_data_hist->plotOn(frame);
    _model->get_total_model()->plotOn(frame);
    _chi_squared = frame->chiSquare();
    delete frame;
}

void fit_objects::delete_fit()
{
    _model->delete_model();
    delete _observable_and_yields->at(0);
}

// Default constructor
fit_objects::fit_objects()
{
    _histogram = nullptr;
    _observable_and_yields = {};
    _roo_data_hist = nullptr;
    _model = nullptr;
    _fit_result = nullptr;
    _chi_squared = 0.0;
    _node = nullptr;
}

// Copy constructor
fit_objects::fit_objects(const fit_objects& fitted_objects)
{
    _histogram = fitted_objects._histogram;
    _observable_and_yields = fitted_objects._observable_and_yields;
    _roo_data_hist = fitted_objects._roo_data_hist;
    _fit_result = fitted_objects._fit_result;
    _model = fitted_objects._model;
    _chi_squared = fitted_objects._chi_squared;
    _node = fitted_objects._node;
}

// Parametrized constructor
fit_objects::fit_objects(
    TH1D* histogram,
    RooArgList* observable_and_yields,
    RooDataHist* roo_data_hist,
    general_model* model,
    RooFitResult* fit_result,
    ROOT::RDF::RNode* node
)
{
    _histogram = histogram;
    _observable_and_yields = observable_and_yields;
    _roo_data_hist = roo_data_hist;
    _model = model;
    _fit_result = fit_result;
    _node = node;
    calc_chisquared();
}

// Assignment operator
fit_objects fit_objects::operator=(const fit_objects& fitted_objects)
{
    _histogram = fitted_objects._histogram;
    _observable_and_yields = fitted_objects._observable_and_yields;
    _roo_data_hist = fitted_objects._roo_data_hist;
    _model = fitted_objects._model;
    _fit_result = fitted_objects._fit_result;
    _chi_squared = fitted_objects._chi_squared;
    _node = fitted_objects._node;
    return *this;
}

yield_outputs::yield_outputs()
{
    _significance = 0.0;
    _sigyield_over_error = 0.0;
    _total_signal_yield = 0;
    _total_background_yield = 0;
    _total_yield = 0;
}

yield_outputs::yield_outputs(
    double significance,
    double sigyield_over_error,
    double total_signal_yield,
    int total_background_yield,
    int total_yield
)
{
    _significance = significance;
    _sigyield_over_error = sigyield_over_error;
    _total_signal_yield = total_signal_yield;
    _total_background_yield = total_background_yield;
    _total_yield = total_yield;
}

yield_outputs::yield_outputs(
    double significance,
    double significance_error,
    double sigyield_over_error,
    double sigyield_over_error_error,
    double total_signal_yield,
    double total_signal_yield_error,
    int total_background_yield,
    double total_background_yield_error,
    int total_yield,
    double total_yield_error
)
{
    _significance = significance;
    _significance_error = significance_error;
    _sigyield_over_error = sigyield_over_error;
    _sigyield_over_error_error = sigyield_over_error_error;
    _total_signal_yield = total_signal_yield;
    _total_signal_yield_error = total_signal_yield_error;
    _total_background_yield = total_background_yield;
    _total_background_yield_error = total_background_yield_error;
    _total_yield = total_yield;
    _total_yield_error = total_yield_error;
};

yield_outputs::yield_outputs(const yield_outputs& yield_results)
{
    _significance = yield_results._significance;
    _significance_error = yield_results._significance_error;
    _sigyield_over_error = yield_results._sigyield_over_error;
    _sigyield_over_error_error = yield_results._sigyield_over_error_error;
    _total_signal_yield = yield_results._total_signal_yield;
    _total_signal_yield_error = yield_results._total_signal_yield_error;
    _total_background_yield = yield_results._total_background_yield;
    _total_background_yield_error = yield_results._total_background_yield_error;
    _total_yield = yield_results._total_yield;
    _total_yield_error = yield_results._total_yield_error;
}

yield_outputs yield_outputs::operator=(const yield_outputs& yield_results)
{
    _significance = yield_results._significance;
    _significance_error = yield_results._significance_error;
    _sigyield_over_error = yield_results._sigyield_over_error;
    _sigyield_over_error_error = yield_results._sigyield_over_error_error;
    _total_signal_yield = yield_results._total_signal_yield;
    _total_signal_yield_error = yield_results._total_signal_yield_error;
    _total_background_yield = yield_results._total_background_yield;
    _total_background_yield_error = yield_results._total_background_yield_error;
    _total_yield = yield_results._total_yield;
    _total_yield_error = yield_results._total_yield_error;
    return *this;
}

fit_results::fit_results()
{
    _yield_results = {};
    _fit_object_results = {};
    _efficiency_results = {};
}

fit_results::fit_results(
    std::vector<yield_outputs> yield_results,
    std::vector<fit_objects> fit_object_results,
    double_vectors efficiency_results
)
{
    _yield_results = yield_results;
    _fit_object_results = fit_object_results;
    _efficiency_results = efficiency_results;
}

fit_results::fit_results(const fit_results& fit_outputs)
{
    _yield_results = fit_outputs._yield_results;
    _fit_object_results = fit_outputs._fit_object_results;
    _efficiency_results = fit_outputs._efficiency_results;
}

fit_results& fit_results::operator=(const fit_results& fit_outputs)
{
    _yield_results = fit_outputs._yield_results;
    _fit_object_results = fit_outputs._fit_object_results;
    _efficiency_results = fit_outputs._efficiency_results;
    return *this;
}
