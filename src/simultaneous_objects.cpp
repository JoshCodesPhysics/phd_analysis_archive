#include "simultaneous_objects.h"

#include "BinnedSPlot.h"
#include "generate_rooplot.h"
#include "prs_accessories.h"
#include "pull_resultstore.h"
#include "PullPlots.h"
#include "ShapeProvider.h"
#include "signal_plot_toolkit.h"
#include "split_by_year_and_polarity.h"
#include "tmva_operations.h"

simultaneous_objects::simultaneous_objects()
{
    // Default constructor for simultaneous objects

    std::vector<std::string> observable_strings =
        {"B0_DTF_M_Bc", "m", "m_{D_{s}D_{m}}", "MeV/c^{2}", "150", "5150", "5450"};
    const char* observable_name = observable_strings[1].c_str();
    const char* observable_title = observable_strings[2].c_str();
    const char* observable_units = observable_strings[3].c_str();
    double observable_start = std::stod(observable_strings[5]);
    double observable_stop = std::stod(observable_strings[6]);
    _observable = new RooRealVar(
        observable_name,
        observable_title,
        observable_start,
        observable_stop,
        observable_units
    );
    _combined_rdatahist = nullptr;
    // _histograms is default initialised as empty
    _simultaneous_pdf = nullptr;
    _shared_params = nullptr;
    _p3_charge = new RooCategory("p3_charge", "p3_charge");
    _p3_charge->defineType("positive_p3");
    _p3_charge->defineType("negative_p3");
    _pull_data = {};
}

simultaneous_objects::simultaneous_objects(
    input_data generic_inputs,
    std::map<std::string, TH1*> histograms,
    bmeson_model* positive_model,
    bmeson_model* negative_model,
    RooSimultaneous* simultaneous_pdf,
    shared_parameters* shared_params
)
{
    // Basic parameterised constructor for simultaneous objects
    std::vector<std::string> observable_strings = generic_inputs.get_observable_strings();
    const char* observable_name = observable_strings[1].c_str();
    const char* observable_title = observable_strings[2].c_str();
    const char* observable_units = observable_strings[3].c_str();
    double observable_start = std::stod(observable_strings[5]);
    double observable_stop = std::stod(observable_strings[6]);
    _observable = new RooRealVar(
        observable_name,
        observable_title,
        observable_start,
        observable_stop,
        observable_units
    );
    _p3_charge = new RooCategory("p3_charge", "p3_charge");
    _p3_charge->defineType("positive_p3");
    _p3_charge->defineType("negative_p3");
    _histograms = histograms;
    std::string data_type = generate_data_type(generic_inputs);
    _combined_rdatahist = new RooDataHist(
        data_type.c_str(),
        data_type.c_str(),
        RooArgList(*_observable),
        *_p3_charge,
        _histograms
    );
    _simultaneous_pdf = simultaneous_pdf;
    _shared_params = shared_params;
    _pull_data = {};
}

simultaneous_objects::simultaneous_objects(
    input_data generic_inputs,
    tmva_objects tmva_info,
    int charge_id_branch,
    std::string unique_name_addon,
    double hilldini_sigma_p
)
{
    // Second parameterised constructor for simultaneous objects.
    // Generating two pdfs based on two histogram cuts (charge > 0 or < 0)
    // and use them to generate a simultaneous CPV model.

    std::string cut_string = generic_inputs.get_cut_string();
    std::vector<std::string> observable_strings = generic_inputs.get_observable_strings();

    // charge_id_branch if non-default should be > 0
    // (hence starting point of 1 in multiple_seed_acp_dist in
    // araw_seed_study.cpp). If new_cb_branches == 1 then use
    // no addon (default p3_ID_CB) else: p3_ID_CB{charge_id_branch}

    // If performing blinded study of real charges, use real branch name p3_ID
    std::string charge_id_addon = (tmva_info._new_cb_branches > 1) ? std::to_string(charge_id_branch) : "1";
    std::string id_branch = generic_inputs._blinded_acp_study ? tmva_info._real_charge_branch
                                                              : tmva_info._id_branch + charge_id_addon;

    std::cout << "Pre snapshot check print\n";
    // Snapshotting and receiving output file paths based on multiple CB
    // branches or just one.
    std::vector<std::string> output_paths = one_or_multiple_branches(generic_inputs, tmva_info);

    std::string_view output_treeview{output_paths[0]};
    std::string_view output_MC_fileview{output_paths[1]};
    std::string_view output_RD_fileview{output_paths[2]};

    generic_inputs.set_path(true, false, output_RD_fileview);
    generic_inputs.set_path(true, true, output_MC_fileview);

    std::vector<std::vector<std::string>> data_properties, combined_data_properties, mc_properties,
        combined_mc_properties;
    bool empty_paths = generic_inputs._rd_ntuple_paths.empty() && generic_inputs._mc_ntuple_paths.empty();

    std::cout << "Pre data collection check print:\n";
    std::cout << "Data collection option: " << generic_inputs._data_collection_option << "\n";

    if (tmva_info._specific_years.empty() && tmva_info._specific_polarities.empty())
    {
        std::cout << "Using non-split snapshotted data...\n";
        generic_inputs.set_path(false, true, output_treeview);
    }
    else if ((generic_inputs._data_collection_option == 0 || generic_inputs._data_collection_option == 2)
             && empty_paths)
    {
        std::cout << "Using split snapshotted data...\n";
        collect_split_collated_data(
            generic_inputs,
            tmva_info,
            data_properties,
            combined_data_properties,
            mc_properties,
            combined_mc_properties
        );
    }
    else if (generic_inputs._data_collection_option == 3 && empty_paths)
    {
        std::cout << "Using all raw data...\n";
        collect_all_ntuple_paths(generic_inputs, tmva_info);
    }

    generic_inputs.set_cut_string((cut_string + " && " + id_branch + " > 0"));

    // Making positive p3 and negative p3 cuts on the ntuple
    ROOT::RDF::RNode positive_p3_node = generate_node(generic_inputs, tmva_info);

    generic_inputs.set_cut_string((cut_string + " && " + id_branch + " < 0"));

    ROOT::RDF::RNode negative_p3_node = generate_node(generic_inputs, tmva_info);

    generic_inputs.set_cut_string(cut_string);

    TH1D* positive_p3_histogram = generate_histogram(positive_p3_node, generic_inputs);
    TH1D* negative_p3_histogram = generate_histogram(negative_p3_node, generic_inputs);

    _total_entries = positive_p3_histogram->GetEntries() + negative_p3_histogram->GetEntries();
    std::cout << "Total histogram yield after cut applied: " << _total_entries << "\n";

    // Generating observable RooRealVar* object
    _observable = generate_observable(generic_inputs);

    const char* data_type = generate_data_type(generic_inputs).c_str();

    _p3_charge = new RooCategory("p3_charge", "p3_charge");
    _p3_charge->defineType("positive_p3");
    _p3_charge->defineType("negative_p3");

    // Histogram map for simultaneous fit
    _histograms["positive_p3"] = positive_p3_histogram;
    _histograms["negative_p3"] = negative_p3_histogram;
    _combined_rdatahist = new RooDataHist(data_type, data_type, RooArgList(*_observable), *_p3_charge, _histograms);

    // Might need to add unique_name_addon into this input
    _shared_params = new shared_parameters(generic_inputs, _observable, unique_name_addon);

    // B0 and Bsbar
    _positive_p3_model = new bmeson_model(
        generic_inputs,
        _observable,
        *_shared_params,
        "positive",
        unique_name_addon,
        hilldini_sigma_p
    );
    // B0bar and Bs
    _negative_p3_model = new bmeson_model(
        generic_inputs,
        _observable,
        *_shared_params,
        "negative",
        unique_name_addon,
        hilldini_sigma_p
    );

    _simultaneous_pdf = new RooSimultaneous(
        ("positive_negative_pdf" + unique_name_addon).c_str(),
        "PDF consisting of B{0,s} and B{0,s} bar models to be fit simultaneously",
        *_p3_charge
    );
    _simultaneous_pdf->addPdf(*_positive_p3_model->get_total_model(), "positive_p3");
    _simultaneous_pdf->addPdf(*_negative_p3_model->get_total_model(), "negative_p3");

    _pull_data = {};

    // --------------- Saving all fit objects --------------------

    // Obtain positive and negative RooDataHists from the TH1* map
    RooDataHist* positive_rdh = new RooDataHist(
        "positive_rdh",
        "positive_rdh",
        RooArgList(*_observable),
        _histograms["positive_p3"]
    );
    RooDataHist* negative_rdh = new RooDataHist(
        "negative_rdh",
        "negative_rdh",
        RooArgList(*_observable),
        _histograms["negative_p3"]
    );

    // Extract parameters and models
    RooArgList* observable_and_yields = new RooArgList(*_observable);

    // Construct fit objects structs for positive and negative models
    fit_objects positive_p3_objects(
        positive_p3_histogram,
        observable_and_yields,
        positive_rdh,
        _positive_p3_model,
        nullptr,
        nullptr
    );

    _positive_p3_fit_objs = positive_p3_objects;

    _positive_p3_fit_objs._observable_and_yields = new RooArgList(
        *_observable,
        *_positive_p3_model->get_signal_yield()
    );

    RooArgList* backgrounds = _positive_p3_model->get_background_yields();
    int arg_size{backgrounds->getSize()};
    for (int i{0}; i < arg_size; i++)
    {
        _positive_p3_fit_objs._observable_and_yields->add(*(backgrounds->at(i)));
    }

    fit_objects negative_p3_objects(
        negative_p3_histogram,
        observable_and_yields,
        negative_rdh,
        _negative_p3_model,
        nullptr,
        nullptr
    );

    _negative_p3_fit_objs = negative_p3_objects;

    _negative_p3_fit_objs._observable_and_yields = new RooArgList(
        *_observable,
        *_negative_p3_model->get_signal_yield()
    );

    backgrounds = _negative_p3_model->get_background_yields();
    for (int i{0}; i < arg_size; i++)
    {
        _negative_p3_fit_objs._observable_and_yields->add(*(backgrounds->at(i)));
    }
}

void simultaneous_objects::set_combined_rdatahist(RooDataHist* combined_rdatahist)
{
    _combined_rdatahist = combined_rdatahist;
}

void simultaneous_objects::set_hist_map(std::map<std::string, TH1*> histograms)
{
    _histograms = histograms;
}

void simultaneous_objects::set_simultaneous_pdf(RooSimultaneous* sim_pdf)
{
    _simultaneous_pdf = sim_pdf;
}

void simultaneous_objects::set_shared_params(shared_parameters* params)
{
    _shared_params = params;
}

RooAddPdf* simultaneous_objects::get_pdf(bool positive_or_negative)
{
    return positive_or_negative ? _positive_p3_model->get_total_model() : _negative_p3_model->get_total_model();
}

RooRealVar* simultaneous_objects::get_observable()
{
    return _observable;
}

RooDataHist* simultaneous_objects::get_combined_rdatahist()
{
    return _combined_rdatahist;
}

std::map<std::string, TH1*> simultaneous_objects::get_hist_map()
{
    return _histograms;
}

RooSimultaneous* simultaneous_objects::get_simultaneous_pdf()
{
    return _simultaneous_pdf;
}

shared_parameters* simultaneous_objects::get_shared_params()
{
    return _shared_params;
}

RooCategory* simultaneous_objects::get_charge_categories()
{
    return _p3_charge;
}

double_vectors simultaneous_objects::get_pull_data()
{
    return _pull_data;
}

void simultaneous_objects::plot_simultaneous(input_data generic_inputs, tmva_objects tmva_info)
{
    // Plotting both pdfs in the simultaneous object after fitting

    std::vector<std::string> observable_strings = generic_inputs.get_observable_strings();
    int ymax = std::stoi(observable_strings[7]);

    std::string plot_dir = generic_inputs.get_plot_directory();
    std::string positive_directory = plot_dir + "Positive_p3_";
    std::string negative_directory = plot_dir + "Negative_p3_";

    for (unsigned i{0}; i < tmva_info._specific_years.size(); i++)
    {
        positive_directory += tmva_info._specific_years[i] + "_";
        negative_directory += tmva_info._specific_years[i] + "_";
    }

    for (unsigned i{0}; i < tmva_info._specific_polarities.size(); i++)
    {
        positive_directory += tmva_info._specific_polarities[i] + "_";
        negative_directory += tmva_info._specific_polarities[i] + "_";
    }

    generic_inputs.set_plot_directory(positive_directory);
    std::string positive_full_path = generate_plot_filename(generic_inputs);

    generic_inputs.set_plot_directory(negative_directory);
    std::string negative_full_path = generate_plot_filename(generic_inputs);
    _observable->setBins(std::stoi(observable_strings[4]));

    generic_inputs.set_plot_directory(plot_dir);

    // Using fit objects to plot positive and negative models
    if (generic_inputs.get_plot_method())
    {
        tim_plotting_method(_positive_p3_fit_objs, ymax, positive_full_path);
        tim_plotting_method(_negative_p3_fit_objs, ymax, negative_full_path);
    }
    else
    {
        TCanvas* rooplot_positive_canvas = new TCanvas(
            "positive_simultaneous_pdf_rooplot",
            "Canvas containing positive pdf mass distribution",
            2560,
            1440
        );
        plot_on_canvas(_positive_p3_fit_objs, ymax, generic_inputs, rooplot_positive_canvas, 1);
        rooplot_positive_canvas->SaveAs((positive_full_path + ".tex").c_str());
        rooplot_positive_canvas->SaveAs((positive_full_path + ".C").c_str());
        rooplot_positive_canvas->SaveAs((positive_full_path + ".svg").c_str());

        TCanvas* rooplot_negative_canvas = new TCanvas(
            "negative_simultaneous_pdf_rooplot",
            "Canvas containing negative pdf mass distribution",
            2560,
            1440
        );
        plot_on_canvas(_negative_p3_fit_objs, ymax, generic_inputs, rooplot_negative_canvas, 2);
        rooplot_negative_canvas->SaveAs((negative_full_path + ".tex").c_str());
        rooplot_negative_canvas->SaveAs((negative_full_path + ".C").c_str());
        rooplot_negative_canvas->SaveAs((negative_full_path + ".svg").c_str());
    }
}

RooFitResult* simultaneous_objects::fit_pdfs(input_data generic_inputs)
{
    // Fit the simultaneous and therefore the positive and negative p3 pdfs

    TStopwatch time_to_fit;
    time_to_fit.Start();


    RooAbsReal* nll;
    // Not sure I know what mh does, but it is not compatible with the new
    // ROOT ENV that I use
    // if (generic_inputs._blinded_acp_study) {
    // nll = _simultaneous_pdf->createNLL(*_combined_rdatahist, "mh");
    // } else {
    // nll = _simultaneous_pdf->createNLL(*_combined_rdatahist);
    // }

    nll = _simultaneous_pdf->createNLL(*_combined_rdatahist);
    RooMinimizer m(*nll);
    m.minimize("Minuit2", "Migrad");
    m.hesse();

    RooFitResult* fit_result = m.save();
    fit_result->correlationMatrix().Print("v");

    _positive_p3_fit_objs.calc_chisquared();
    _negative_p3_fit_objs.calc_chisquared();
    std::cout << "---------------------------------\n";
    std::cout << "POSITIVE CHI^2: " << _positive_p3_fit_objs._chi_squared << "\n";
    std::cout << "NEGATIVE CHI^2: " << _negative_p3_fit_objs._chi_squared << "\n";
    std::cout << "---------------------------------\n";

    time_to_fit.Stop();

    for (bmeson_model* full_model : {_positive_p3_model, _negative_p3_model})
    {
        for (bool b0_or_bs : {true, false})
        {
            generic_inputs.set_b0_or_bs(b0_or_bs);
            full_model->print_formula_yield(generic_inputs);
        }
    }

    check_fit_convergence(fit_result, generic_inputs);
    _positive_p3_fit_objs._fit_result = fit_result;
    _negative_p3_fit_objs._fit_result = fit_result;

    return fit_result;
}

toy_objects simultaneous_objects::generate_acp_toy_study(
    input_data generic_inputs,
    int samples,
    double fixed_b0,
    double fixed_bs,
    bool fix_or_not
)
{
    // Generate the A_CP toy study object from the simultaneous fit.
    // Fit the pdfs before calling this function if you want the
    // parameters to be tuned before the study

    using namespace RooFit;

    if (fix_or_not)
    {
        _shared_params->get_acp(true)->setVal(fixed_b0);
        _shared_params->get_acp(false)->setVal(fixed_bs);
    }

    std::vector<RooDataHist*> unfiltered_datasets;
    std::vector<RooDataHist*> pos_datasets;
    std::vector<RooDataHist*> neg_datasets;
    std::vector<RooDataHist*> sample_datasets;
    std::vector<RooFitResult*> sample_fits;
    std::cout << "Generating toy study with same number of entries: " << _total_entries << "\n";

    int num_convergent_samples{0};

    TStopwatch time_to_gen, time_to_fit;
    time_to_gen.Start();
    for (int i{0}; i < samples; i++)
    {
        std::cout << "\n\nGenerating " << i << "th dataset...\n\n";
        std::cout << "_total_entries: " << _total_entries << "\n";
        unfiltered_datasets.push_back(
            _simultaneous_pdf->generate(RooArgSet(*_observable, *_p3_charge))->binnedClone()
        );
    }
    time_to_gen.Stop();
    std::cout << "Time to generate datasets:\n";
    time_to_gen.Print();

    time_to_fit.Start();

    std::vector<double> araw_b0_values, araw_bs_values;
    for (int i{0}; i < samples; i++)
    {
        std::cout << "\n\nFitting " << i << "th dataset...\n\n";
        RooAbsReal* nll = _simultaneous_pdf->createNLL(*unfiltered_datasets[i]);
        RooMinimizer m(*nll);
        m.minimize("Minuit2", "Migrad");
        m.hesse();
        RooFitResult* fitres = m.save();
        fitres->correlationMatrix().Print("v");
        if (check_fit_convergence(fitres, generic_inputs))
        {
            num_convergent_samples++;
            sample_datasets.push_back(unfiltered_datasets[i]);
            sample_fits.push_back(fitres);
            double araw_b0 = _shared_params->get_acp(true)->getValV();
            double araw_bs = _shared_params->get_acp(false)->getValV();

            araw_b0_values.push_back(araw_b0);
            araw_bs_values.push_back(araw_bs);
        }
    }
    time_to_fit.Stop();
    std::cout << "Time to fit datasets:\n";
    time_to_fit.Print();

    std::cout << "Number of convergent samples: " << num_convergent_samples << "\n";

    // Refitting to original dataset
    fit_pdfs(generic_inputs);

    RooRealVar* acp_b0 = _shared_params->get_acp(true);
    RooRealVar* acp_bs = _shared_params->get_acp(false);

    double araw_b0 = acp_b0->getValV();
    double araw_bs = acp_bs->getValV();
    std::cout << "A_raw B0, A_raw Bs: " << araw_b0 << ", " << araw_bs << "\n";


    std::cout << "A_raw B0, A_raw Bs toy values:\n";
    for (unsigned i{0}; i < araw_b0_values.size(); i++)
    {
        std::cout << araw_b0_values[i] << ", " << araw_bs_values[i] << "\n";
    }

    double average_araw_b0 = std::reduce(araw_b0_values.begin(), araw_b0_values.end())
                             / (araw_b0_values.size() * 1.0);
    double average_araw_bs = std::reduce(araw_bs_values.begin(), araw_bs_values.end())
                             / (araw_bs_values.size() * 1.0);

    std::cout << "Average araw b0, bs: " << average_araw_b0 << ", " << average_araw_bs << "\n";

    return toy_objects(
        sample_datasets,
        sample_fits,
        num_convergent_samples,
        _observable,
        _p3_charge,
        fixed_b0,
        fixed_bs,
        _shared_params
    );
}

void simultaneous_objects::plot_acp_toy_study(RooMCStudy* toy_study, input_data generic_inputs)
{
    // Function to draw plots of the following distributions:
    // 1) A_CP values calculated from fitting to many randomised toy datasets,
    // enabling the measurement of the mean and RMS values
    // 2) The associated A_CP error values calculated from the fit
    // 3) The pulls of the A_CP values calculated from the fit

    using namespace RooFit;
    int number_of_bins = std::stoi(generic_inputs.get_observable_strings()[4]);

    RooRealVar* acp_b0 = _shared_params->get_acp(true);
    RooRealVar* acp_bs = _shared_params->get_acp(false);

    double araw_b0 = acp_b0->getValV();
    double araw_bs = acp_bs->getValV();
    std::cout << "A_raw B0, A_raw Bs: " << araw_b0 << ", " << araw_bs << "\n";


    std::vector<RooPlot*> dists = {
        toy_study->plotParam(*acp_b0, Bins(number_of_bins)),
        toy_study->plotParam(*acp_bs, Bins(number_of_bins)),
        toy_study->plotError(*acp_b0, Bins(number_of_bins)),
        toy_study->plotError(*acp_bs, Bins(number_of_bins)),
        toy_study->plotPull(*acp_b0, Bins(number_of_bins), FitGauss(true)),
        toy_study->plotPull(*acp_bs, Bins(number_of_bins), FitGauss(true))
    };

    gStyle->SetOptStat(0);

    std::vector<std::string> plot_names =
        {"b0_araw_mean", "bs_araw_mean", "b0_araw_error", "bs_araw_error", "b0_araw_pull", "bs_araw_pull"};
    std::vector<std::string> plot_xaxes = {
        "A_{\\text{raw}}(B^0)",
        "A_{\\text{raw}}(B^0_{\\text{s}})",
        "\\sigma(A_{\\text{raw}}(B^0))",
        "\\sigma(A_{\\text{raw}}(B^0_{\\text{s}}))",
        "A_{\\text{raw}}(B^0)\\text{ Pull}",
        "A_{\\text{raw}}(B^0_{\\text{s}})\\text{ Pull}"
    };


    for (unsigned i{0}; i < dists.size(); i++)
    {
        TCanvas* toy_study_canvas = new TCanvas(
            plot_names[i].c_str(),
            "Canvas containing toy study plots for the A_raw parameter",
            2560,
            1440
        );
        gPad->SetLeftMargin(0.15);
        gPad->SetBottomMargin(0.3);
        dists[i]->GetYaxis()->SetTitleOffset(0.775);
        dists[i]->GetYaxis()->SetTitleSize(0.095);
        dists[i]->GetYaxis()->SetLabelSize(0.09);
        dists[i]->GetXaxis()->SetTitleOffset(0.85);
        dists[i]->GetXaxis()->SetTitleSize(0.095);
        dists[i]->GetXaxis()->SetLabelSize(0.09);
        dists[i]->GetXaxis()->SetTitle(plot_xaxes[i].c_str());
        dists[i]->GetYaxis()->SetTitle("Entries");
        dists[i]->GetYaxis()->SetNdivisions(510);
        dists[i]->GetXaxis()->SetNdivisions(510);
        dists[i]->Draw();
        std::string plot_full_path = generic_inputs.get_plot_directory() + plot_names[i] + "_pull_study";
        toy_study_canvas->SaveAs((plot_full_path + ".tex").c_str());
        toy_study_canvas->SaveAs((plot_full_path + ".C").c_str());
        toy_study_canvas->SaveAs((plot_full_path + ".svg").c_str());
    }
}

void simultaneous_objects::generate_and_plot_toy_mc_study(input_data generic_inputs, int samples, bool print_toy_sample)
{
    // Generate and plot the distributions acquired from the A_CP toy study.

    // Force this to read prefiltered split data
    generic_inputs._data_collection_option = 2;
    this->fit_pdfs(generic_inputs);
    toy_objects toy_objs = generate_acp_toy_study(generic_inputs, samples);

    RooMCStudy* toy_study = new RooMCStudy(*_simultaneous_pdf, RooArgSet(*_observable, *_p3_charge));

    for (unsigned i{0}; i < toy_objs._sample_fits.size(); i++)
    {
        toy_study->addFitResult(*toy_objs._sample_fits[i]);
    }

    this->plot_acp_toy_study(toy_study, generic_inputs);
}

std::vector<double> acp_loop_prep(std::vector<double> initial_acp_minmaxres)
{
    // Prepares acp values to be looped over, the acp count and the result
    // vector capacity

    double acp_min = initial_acp_minmaxres[0];
    double acp_max = initial_acp_minmaxres[1];
    double acp_resolution = initial_acp_minmaxres[2];
    std::vector<double> acp_values;
    acp_values.reserve((int) ((acp_max - acp_min) / acp_resolution) + 1);
    int acp_count{0};

    // For calculating one point
    if (abs(acp_resolution) > abs(acp_max - acp_min))
    {
        std::cout << "Resolution larger than araw range."
                     "Calculating araw min pair\n";
        acp_values.push_back(acp_min);
        acp_count = 1;
    }
    else
    {
        std::cout << "Capacity: " << acp_values.capacity() << "\n";
        double acp_append{acp_min};
        while (acp_append < acp_max + acp_resolution)
        {
            acp_values.push_back(acp_append);
            acp_count++;
            acp_append += acp_resolution;
        }
    }

    for (int i{0}; i < acp_count; i++)
    {
        std::cout << "acp_value[" << i << "]: " << acp_values[i] << "\n";
    }

    std::cout << "Length of A_RAW axis: " << acp_count << "\n";

    // Reserving N^2 spaces -> there are two loops and N iterations per loop
    acp_values.push_back((double) acp_count);

    return acp_values;
}

void simultaneous_objects::pull_variance_width_distribution(
    input_data generic_inputs,
    int samples,
    std::vector<double> initial_acp_minmaxres,
    double b0bsacp_fixed[2]
)
{
    // Function to generate a range of pull mean and pull width values from
    // toy studies starting with a range of A_CP values.

    using namespace RooFit;

    std::vector<double> acp_vector = acp_loop_prep(initial_acp_minmaxres);
    int acp_count = (int) acp_vector.rbegin()[0];
    std::vector<double> acp_values = std::vector<double>(acp_vector.begin(), acp_vector.end() - 1);

    std::string toypull_stats_path = generic_inputs.get_output_rootfile_directory() + std::to_string(samples)
                                     + "sample_toystudy.root";

    pull_resultstore pull_results(
        toypull_stats_path,
        generic_inputs,
        acp_count,
        acp_values,
        this,
        samples,
        _shared_params,
        _observable,
        _p3_charge,
        b0bsacp_fixed[0],
        b0bsacp_fixed[1]
    );

    _pull_data = pull_results.pullvec_output();
}

void simultaneous_objects::plot_pull_distributions(input_data generic_inputs)
{
    // Calling plot pull function from prs_accessories.{h/cpp}

    plot_pull_dists(generic_inputs, _pull_data);
}

// Possible reusable code
/*
std::vector<TObject*> deletables =
{pos_canvas, pos_hdata, pos_residual_hist, neg_canvas,
neg_hdata, neg_residual_hist};
for (TObject* d: deletables) {
  if (d != nullptr) {
    delete d;
  }
}
for (unsigned l{0}; l < pos_histograms.size(); l++) {
  if (pos_histograms[i] != nullptr) {
    delete pos_histograms[i];
  }
  if (neg_histograms[i] != nullptr) {
    delete neg_histograms[i];
  }
}
*/
