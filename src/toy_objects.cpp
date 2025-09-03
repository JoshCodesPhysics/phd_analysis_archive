#include "toy_objects.h"

#include "fit_results.h"
#include "shared_parameters.h"
// #include "simultaneous_objects.h"
#include "input_data.h"
#include "meson_models.h"
#include "ShapeProvider.h"
#include "signal_plot_toolkit.h"
#include "tmva_operations.h"

toy_objects::toy_objects(
    std::vector<RooDataHist*> sample_datasets,
    std::vector<RooFitResult*> sample_fits,
    int num_convergent_samples,
    RooRealVar* observable,
    RooCategory* p3_charge,
    double initial_acp_b0,
    double initial_acp_bs,
    shared_parameters* shared_params
)
{
    // Parameterised constructor for toy_objects

    _sample_datasets = sample_datasets;
    _sample_fits = sample_fits;
    _initial_acp_b0 = initial_acp_b0;
    _initial_acp_bs = initial_acp_bs;
    for (unsigned i{0}; i < sample_fits.size(); i++)
    {
        RooArgList params = _sample_fits[i]->floatParsFinal();
        params.add(sample_fits[i]->constPars());
        // Adding araw pulls
        std::string acpb0_name = shared_params->get_acp(true)->GetName();
        std::string acpbs_name = shared_params->get_acp(false)->GetName();
        RooRealVar* b0acp_var = (RooRealVar*) (sample_fits[i]->floatParsFinal().find(acpb0_name.c_str()));
        RooRealVar* acp_b0pull = new RooRealVar(
            (acpb0_name + "pull").c_str(),
            "acp_b0pull",
            (_initial_acp_b0 - b0acp_var->getValV()) / b0acp_var->getError()
        );

        RooRealVar* bsacp_var = (RooRealVar*) (sample_fits[i]->floatParsFinal().find(acpbs_name.c_str()));
        RooRealVar* acp_bspull = new RooRealVar(
            (acpbs_name + "pull").c_str(),
            "acp_bspull",
            (_initial_acp_bs - bsacp_var->getValV()) / bsacp_var->getError()
        );
        params.add(*acp_b0pull);
        params.add(*acp_bspull);
        if (i == 0)
        {
            _fit_dataset = new RooDataSet("sample_dataset", "Sample dataset", RooArgSet(params));
        }
        _fit_dataset->add(params);
    }
    _num_convergent_samples = num_convergent_samples;
}

toy_objects::toy_objects(const toy_objects& toy_copy)
{
    // Copy constructor for toy_objects

    _sample_datasets.clear();
    _sample_fits.clear();
    _sample_datasets = toy_copy._sample_datasets;
    _sample_fits = toy_copy._sample_fits;
    _fit_dataset = toy_copy._fit_dataset;
    _num_convergent_samples = toy_copy._num_convergent_samples;
}

toy_objects toy_objects::operator=(const toy_objects& toy_copy)
{
    // Operator = overload

    _sample_datasets.clear();
    _sample_fits.clear();
    _sample_datasets = toy_copy._sample_datasets;
    _sample_fits = toy_copy._sample_fits;
    _fit_dataset = toy_copy._fit_dataset;
    _num_convergent_samples = toy_copy._num_convergent_samples;
    return *this;
}