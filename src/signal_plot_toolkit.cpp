#include "signal_plot_toolkit.h"

#include "BinnedSPlot.h"
#include "ExtendedCruijff.h"
#include "general_model.h"
#include "generate_rooplot.h"
#include "meson_models.h"
#include "PullPlots.h"
#include "RooHILLdini.h"
#include "RooHORNSdini.h"
#include "ShapeProvider.h"
#include "split_by_year_and_polarity.h"
#include "tmva_operations.h"
#include "utils.h"

using namespace ROOT::RDF;

ROOT::RDF::RNode generate_node(
    input_data generic_inputs,
    tmva_objects tmva_info,
    ROOT::RDF::RNode* optional_input_node,
    bool apply_mva_or_not
)
{
    // This function returns the filtered RNode from an RDataframe
    // object generated from an ntuple file path and the TTree path.
    // Note the filter strings do nothing by default until specified.

    bool mc_or_rd = generic_inputs.get_mc_or_rd();
    std::vector<std::string> ntuples;
    if (generic_inputs._mc_ntuple_paths.empty() && generic_inputs._rd_ntuple_paths.empty())
    {
        ntuples = {std::string(generic_inputs.get_path(true, mc_or_rd))};
    }
    else
    {
        ntuples = generic_inputs.get_paths(mc_or_rd);
    }
    std::string_view decay_tree = generic_inputs.get_path(false, mc_or_rd);
    std::string sim_background = generic_inputs.get_sim_background();
    std::string cut_string = generic_inputs.get_cut_string();

    ROOT::RDF::RNode node = ROOT::RDataFrame(decay_tree, ntuples).Filter("true");

    if (apply_mva_or_not)
    {
        node = apply_mva(tmva_info, node, tmva_info._mva_name);
    }

    // If plotting RD, remove the sim_background filter used for MC
    sim_background = (mc_or_rd && tmva_info._specific_years.empty() && tmva_info._specific_polarities.empty())
                         ? sim_background
                         : "true";

    for (std::string filter : {sim_background, cut_string})
    {
        if (filter != "true")
        {
            std::cout << "Applying cut: " << filter << "\n";
            std::cout << "to ntuple(s): ";
            for (std::string ntuple : ntuples)
            {
                std::cout << ntuple << " ";
            }
            std::cout << "\n";
        }
    }

    if (optional_input_node == nullptr)
    {
        return node.Filter(cut_string + " && " + sim_background);
    }
    else
    {
        return optional_input_node->Filter(cut_string + " && " + sim_background);
    }
}

TH1D* generate_histogram(ROOT::RDF::RNode node, input_data generic_inputs)
{
    // This function generates a histogram from a dataframe node generated
    // by generate_node and input data regarding the observable variable

    std::vector<std::string> observable_strings = generic_inputs.get_observable_strings();
    std::string_view observable_sv = observable_strings[0];
    const char* observable_cc = observable_strings[0].c_str();

    int number_of_bins = std::stoi(observable_strings[4]);
    double observable_start = std::stod(observable_strings[5]);
    double observable_stop = std::stod(observable_strings[6]);

    if (generic_inputs._mc_or_rd)
    {
        observable_start = 5205;
        observable_stop = 5345;
    }

    int ymax = std::stoi(observable_strings[7]);

    TH1D* histogram = dynamic_cast<TH1D*>(
        node.Histo1D({observable_cc, observable_cc, number_of_bins, observable_start, observable_stop}, observable_sv)
            ->Clone()
    );

    // Setting y axis range
    histogram->GetYaxis()->SetRangeUser(1, ymax);
    histogram->DrawCopy();

    return histogram;
}

RooRealVar* generate_observable(input_data generic_inputs)
{
    // Generate observable to be used in the fit model

    // Observable object parameters
    std::vector<std::string> observable_strings = generic_inputs.get_observable_strings();

    const char* observable_name = observable_strings[1].c_str();
    const char* observable_title = observable_strings[2].c_str();
    const char* observable_units = observable_strings[3].c_str();
    double observable_start = std::stod(observable_strings[5]);
    double observable_stop = std::stod(observable_strings[6]);

    // Generating observable object
    RooRealVar* observable = new RooRealVar(
        observable_name,
        observable_title,
        observable_start,
        observable_stop,
        observable_units
    );
    return observable;
}

std::string generate_data_type(input_data generic_inputs)
{
    // Returns data type string based on MC or RD bool

    std::string data_type;
    bool mc_or_rd = generic_inputs.get_mc_or_rd();

    if (mc_or_rd)
    {
        data_type = "MC";
    }

    else
    {
        data_type = "RD";
    }

    return data_type;
}

bool check_fit_convergence(const RooFitResult* fit_result, input_data generic_inputs)
{
    // Flag failed fit convergence.

    std::string cut_string = generic_inputs.get_cut_string();
    int convergence_status = fit_result->status();
    bool fit_fail = convergence_status != 0;

    if (fit_fail)
    {
        std::cout << "############################################\n"
                  << "############ FIT DID NOT CONVERGE ##########\n"
                  << "############################################\n"
                  << "(for cut: '" << cut_string << "'\n";
        fit_result->floatParsFinal().Print("v");
        fit_result->constPars().Print("v");
        std::cout << "\n";
    }

    return !fit_fail;
}

fit_objects generate_and_fit_model(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::string unique_name_addon,
    ROOT::RDF::RNode* optional_input_node,
    bool apply_mva_or_not,
    bool charmless_background_fit
)
{
    // Generate and fit model to input data, then calculate the resulting
    // yields and yield ratios

    // RDF node from a filtered/unfiltered RDataframe object used to
    // generate data histogram

    std::vector<std::string> observable_strings = generic_inputs.get_observable_strings();

    // This does not have MLP
    ROOT::RDF::RNode node = generate_node(generic_inputs, tmva_info, optional_input_node, apply_mva_or_not);

    ROOT::RDF::RNode* ported_node = new ROOT::RDF::RNode(node);
    TH1D* histogram = generate_histogram(node, generic_inputs);

    // Generating observable object
    RooRealVar* observable = generate_observable(generic_inputs);

    const char* data_type = generate_data_type(generic_inputs).c_str();

    RooDataHist* roo_data_hist = new RooDataHist(data_type, data_type, RooArgList(*observable), histogram);

    // --------------- Generating signal models -----------------
    RooAbsArg* sig_yield;
    RooArgList* backgrounds;
    general_model* model;
    RooFitResult* fit_result;

    // Model d meson
    if (generic_inputs.get_fit_d_or_b())
    {
        model = new dmeson_model(generic_inputs, observable, unique_name_addon);

        sig_yield = model->get_signal_yield();
        backgrounds = model->get_background_yields();

        // ------- Fit the total pdf model to the roo_data_hist -------
        fit_result = model->fit_to_hist(generic_inputs, roo_data_hist);

        // Else model the b meson.
    }
    else
    {
        model = new bmeson_model(generic_inputs, observable, unique_name_addon, charmless_background_fit);

        sig_yield = model->get_signal_yield();
        // comb and hilldini
        backgrounds = model->get_background_yields();

        fit_result = model->fit_to_hist(generic_inputs, roo_data_hist);
    }

    std::cout << "\nFit Results: \n";
    fit_result->printValue(std::cout);
    std::cout << "\n";

    check_fit_convergence(fit_result, generic_inputs);

    RooArgList* observable_and_yields = new RooArgList(*observable, *sig_yield);

    for (int i{0}; i < backgrounds->getSize(); i++)
    {
        observable_and_yields->add(*(backgrounds->at(i)));
    }


    /*std::cout << "Printing roorealvar vector values: \n";
    for (auto rrv: observable_and_yields) {
        rrv->printValue(std::cout);
        std::cout << "\n";
    }*/

    // Return TH1D histogram, RooRealVar's, RooDataHist and PDF models in a
    // struct. observable_and_yields contains observable, sig_yield and then
    // the rest are background yields (in that order).
    fit_objects fitted_objects(histogram, observable_and_yields, roo_data_hist, model, fit_result, ported_node);

    return fitted_objects;
}

int calc_total_background_yield(fit_objects fitted_objects)
{
    // Return sum of all RooRealVar yields


    RooArgList* backgrounds = new RooArgList();
    int arg_size{fitted_objects._observable_and_yields->getSize()};
    if (arg_size <= 2)
    {
        std::cout << "signal_plot_toolkit:262 "
                     "fitted_objects._observable_and_yields too small to calculate "
                     "backgrounds.\n";
        exit(0);
    }
    for (int i{2}; i < arg_size; i++)
    {
        std::cout << "Evaluating yield of " << fitted_objects._observable_and_yields->at(i)->GetName() << "\n";
        backgrounds->add(*(fitted_objects._observable_and_yields->at(i)));
    }

    int total{0};
    std::cout << "Printing total background yield\n";
    for (int i{0}; i < arg_size - 2; i++)
    {
        total += dynamic_cast<RooAbsReal*>(backgrounds->at(i))->getValV();
        std::cout << "total background yield: " << total << "\n";
    }

    return total;
}

double calc_total_background_yield_error(fit_objects fitted_objects)
{
    // Return sum of all RooRealVar yields

    RooArgList* backgrounds = new RooArgList();
    std::cout << "Background yield errors\n";
    int arg_size{fitted_objects._observable_and_yields->getSize()};
    std::cout << "observable and yields Arg size: " << arg_size << "\n";
    if (arg_size < 4)
    {
        std::cout << "observable and yields Arg size: " << arg_size << "\n";
        std::cout << "Exiting...\n";
        exit(0);
    }
    std::cout << "Adding backgrounds\n";
    for (int i{2}; i < arg_size; i++)
    {
        backgrounds->add(*(fitted_objects._observable_and_yields->at(i)));
    }

    int total{0};
    std::cout << "Printing total background yield error\n";
    for (int i{0}; i < arg_size - 2; i++)
    {
        RooRealVar* back = dynamic_cast<RooRealVar*>(backgrounds->at(i));
        if (back)
        {
            total += back->getError();
        }
        std::cout << "total background yield: " << total << "\n";
    }

    return total;
}

int calc_total_yield(fit_objects fitted_objects, input_data generic_inputs, int s_b_or_sb)
{
    // This function outputs the total signal yield from a model fit
    // (cut or uncut) of MC or real data (RD).
    // If MC data then output number of histogram entries, and if RD
    // then output the values generated from the fitted RooRealVar
    // objects.

    TH1D* histogram = fitted_objects._histogram;
    RooAbsReal* signal_yield = dynamic_cast<RooRealVar*>((fitted_objects._observable_and_yields)->at(1));

    int yield{0};

    if (generic_inputs.get_mc_or_rd())
    {
        yield = histogram->GetEntries();
        // If real data then extract yield from RooRealVar's
    }
    else
    {
        // Case for just signal yield output (S)
        if (s_b_or_sb == 0)
        {
            yield = signal_yield->getValV();
        }

        // Case for just background yield output (B)
        else if (s_b_or_sb == 1)
        {
            yield = calc_total_background_yield(fitted_objects);
        }

        // Case for sum of signal and background (S+B)
        else
        {
            yield = signal_yield->getValV() + calc_total_background_yield(fitted_objects);
        }
    }

    return yield;
}

double calc_total_yield_error(fit_objects fitted_objects, input_data generic_inputs, int s_b_or_sb)
{
    // This function outputs the total signal yield from a model fit
    // (cut or uncut) of MC or real data (RD).
    // If MC data then output number of histogram entries, and if RD
    // then output the values generated from the fitted RooRealVar
    // objects.

    TH1D* histogram = fitted_objects._histogram;
    RooRealVar* signal_yield = dynamic_cast<RooRealVar*>((fitted_objects._observable_and_yields)->at(1));


    // Checking if value has error
    if (s_b_or_sb == 0)
    {
        if (generic_inputs.get_mc_or_rd())
        {
            double yield_error{0};
            histogram->IntegralAndError(0, 150, yield_error, "");
            return yield_error;
            // If real data then extract yield from RooRealVar's
        }
        else
        {
            return signal_yield->getError();
        }
    }
    else if (s_b_or_sb == 1)
    {
        return calc_total_background_yield_error(fitted_objects);
        // Case for sum of signal and background (S+B)
    }
    else
    {
        return std::sqrt(
            std::pow(signal_yield->getError(), 2)
            + std::pow(calc_total_background_yield_error(fitted_objects), 2)
        );
    }
}

std::vector<double> calc_signal_significance_and_error(
    fit_objects fitted_objects,
    input_data generic_inputs,
    int total_postcut_signal,
    int total_postcut_background,
    double total_postcut_signal_error,
    double total_postcut_background_error
)
{
    // Computes the signal significance by integrating the
    // fitted signal and background pdfs in a certain peak range.

    RooRealVar* observable = dynamic_cast<RooRealVar*>((fitted_objects._observable_and_yields)->at(0));
    RooAddPdf* signal_pdf = fitted_objects._model->get_signal_model();
    RooAddPdf* background_pdf = fitted_objects._model->get_background_model();
    double background_peak_min = generic_inputs.get_peak_minmax(true);
    double background_peak_max = generic_inputs.get_peak_minmax(false);
    double middle = (background_peak_min + background_peak_max) / 2;
    double width = background_peak_max - middle;
    double signal_peak_min = middle - 2 * width;
    double signal_peak_max = middle + 2 * width;
    // Decided to just make everything a 3 sigma window around the mean
    // peak_minmax is 1.5 sigma
    background_peak_min = signal_peak_min;
    background_peak_max = signal_peak_max;

    std::cout << "Signal pdf: ";
    signal_pdf->Print();
    std::cout << "\nBackground pdf: ";
    background_pdf->Print();
    std::cout << "\n";

    std::string significance_variable = generic_inputs.get_b0_or_bs() ? "m(B0)" : "m(Bs)";
    std::cout << "Background peak range: " << background_peak_min << " < " << significance_variable << " < "
              << background_peak_max << " MeV\n";

    RooArgSet nset(*observable);
    std::cout << "Signal normalized over observable range: " << signal_pdf->getVal(&nset) << "\n";

    std::cout << "Background normalized over observable range: " << background_pdf->getVal(&nset) << "\n";

    observable->setRange("peak_range", signal_peak_min, signal_peak_max);
    RooAbsReal* signal_peak_integral = signal_pdf->createIntegral(
        *observable,
        RooFit::NormSet(*observable),
        RooFit::Range("peak_range")
    );

    double signal_integral_value{signal_peak_integral->getVal()};
    double signal_integral_value_error{
        signal_peak_integral->getPropagatedError(*fitted_objects._fit_result, *observable)
    };
    std::cout << "Signal integral in peak range: " << signal_integral_value << " +/- "
              << signal_integral_value_error << "\n";
    std::cout << "Total postcut signal: " << total_postcut_signal << " +/- " << total_postcut_signal_error
              << "\n";

    observable->setRange("peak_range", background_peak_min, background_peak_max);
    RooAbsReal* background_integral = background_pdf->createIntegral(
        *observable,
        RooFit::NormSet(*observable),
        RooFit::Range("peak_range")
    );
    double background_integral_value{background_integral->getVal()};
    double background_integral_value_error{
        background_integral->getPropagatedError(*fitted_objects._fit_result, *observable)
    };
    std::cout << "Background integral in peak range: " << background_integral_value << " +/- "
              << background_integral_value_error << "\n";
    std::cout << "Total postcut background: " << total_postcut_background << " +/- "
              << total_postcut_background_error << "\n";

    double signal_peak_total{signal_integral_value * total_postcut_signal};
    double signal_peak_total_error = signal_peak_total
                                     * std::sqrt(
                                         std::pow((1.0 * signal_integral_value_error / signal_integral_value), 2)
                                         + std::pow((1.0 * total_postcut_signal_error / total_postcut_signal), 2)
                                     );

    double background_total{background_integral_value * total_postcut_background};
    double background_total_error = background_total
                                    * std::sqrt(
                                        std::pow(
                                            (1.0 * background_integral_value_error / background_integral_value),
                                            2
                                        )
                                        + std::pow(
                                            (1.0 * total_postcut_background_error / total_postcut_background),
                                            2
                                        )
                                    );

    std::cout << "Peak range yields (S | B): " << signal_peak_total << " +/- " << signal_peak_total_error
              << " | " << background_total << " +/- " << background_total_error << "\n";

    double splusb = signal_peak_total + background_total;
    double splusb_error = std::sqrt(std::pow(signal_peak_total_error, 2) + std::pow(background_total_error, 2));
    std::cout << "S + B: " << splusb << " +/- " << splusb_error << "\n";
    double sqrt_splusb = std::sqrt(signal_peak_total + background_total);
    double sqrt_splusb_error = 0.5 * (splusb_error / std::sqrt(splusb));
    std::cout << "sqrt(S + B): " << sqrt_splusb << " +/- " << sqrt_splusb_error << "\n";

    double significance = 1.0 * signal_peak_total / sqrt_splusb;

    double significance_error = significance <= 0
                                    ? 0.0
                                    : significance
                                          * std::sqrt(
                                              std::pow(1.0 * signal_peak_total_error / signal_peak_total, 2)
                                              + std::pow(sqrt_splusb_error / sqrt_splusb, 2)
                                          );

    std::cout << "Signal significance: " << significance << " +/- " << significance_error << "\n";

    return {significance, significance_error};
}

double calc_sigyield_over_error(input_data generic_inputs, fit_objects fitted_objects, double sigyield)
{
    // Calculate statistical signficance of signal yield by dividing it by
    // the error

    RooRealVar* signal_yield = dynamic_cast<RooRealVar*>((fitted_objects._observable_and_yields)->at(1));
    double error = signal_yield->getError();

    if (generic_inputs.get_mc_or_rd())
    {
        return 0.0;
    }
    else
    {
        return sigyield / error;
    }
}

double calc_sigyield_over_error_error(input_data generic_inputs, fit_objects fitted_objects, double sigyield)
{
    // Calculate statistical signficance of signal yield by dividing it by
    // the error

    if (generic_inputs.get_mc_or_rd())
    {
        return 0.0;
    }
    else
    {
        // Error over error
        return 1.0;
    }
}

yield_outputs yield_calculations(input_data generic_inputs, fit_objects fitted_objects)
{
    // Calculate signal, background and total yield (as well as S/((S+B))^0.5)
    // from the RooRealVars in the RD case or calculate signal yield
    // (= total yield) from the number of histogram entries in the MC case.

    bool mc_or_rd = generic_inputs.get_mc_or_rd();

    int total_signal_yield, total_yield_result, total_background_yield;
    double significance, sigyield_over_error;
    double total_signal_yield_error, total_yield_result_error, total_background_yield_error,
        significance_error, sigyield_over_error_error;

    // If mc, this is just signal. Else, it is S + B
    total_yield_result = calc_total_yield(
        fitted_objects,
        generic_inputs,
        2  // s_b_or_sb
    );

    total_yield_result_error = calc_total_yield_error(fitted_objects, generic_inputs, 2);

    std::cout << "after yield error calc\n";

    // MC case
    if (mc_or_rd)
    {
        total_signal_yield = total_yield_result;
        total_signal_yield_error = total_yield_result_error;
        total_background_yield = 0;
        total_background_yield_error = 0;
        significance = 0;
        significance_error = 0;
    }

    // RD case
    else
    {
        // Calculate the signal yield only for a 'post-cut' fit.
        // The point of this is to calculate efficiency for RD by fitting to
        // uncut data and then cut data, and then calculating the ratio of
        // signal events before and after.
        total_signal_yield = calc_total_yield(
            fitted_objects,
            generic_inputs,
            0  // s_b_or_sb
        );
        total_signal_yield_error = calc_total_yield_error(
            fitted_objects,
            generic_inputs,
            0  // s_b_or_sb
        );

        // Calculate the background yield for the same fit
        total_background_yield = calc_total_yield(fitted_objects, generic_inputs, 1);
        total_background_yield_error = calc_total_yield_error(fitted_objects, generic_inputs, 1);

        // Calculate S/((S+B))^0.5 from the signal and background RooRealVar's
        std::vector<double> significance_values = calc_signal_significance_and_error(
            fitted_objects,
            generic_inputs,
            total_signal_yield,
            total_background_yield,
            total_signal_yield_error,
            total_background_yield_error
        );

        significance = significance_values[0];
        significance_error = significance_values[1];
    }

    sigyield_over_error = calc_sigyield_over_error(generic_inputs, fitted_objects, total_signal_yield);
    sigyield_over_error_error = calc_sigyield_over_error_error(generic_inputs, fitted_objects, total_signal_yield);

    yield_outputs return_outputs(
        significance,
        significance_error,
        sigyield_over_error,
        sigyield_over_error_error,
        total_signal_yield,
        total_signal_yield_error,
        total_background_yield,
        total_background_yield_error,
        total_yield_result,
        total_yield_result_error
    );

    return return_outputs;
}

yield_outputs fit_and_calculate_yields(input_data generic_inputs, tmva_objects tmva_info)
{
    // Execute model fit and then extract the resulting yield calculations
    // from the fit variables. Return a (yield_output) tuple of the results.

    // Extract the relevant fit objects from the model generation function
    fit_objects fitted_objects = generate_and_fit_model(generic_inputs, tmva_info);

    return yield_calculations(generic_inputs, fitted_objects);
}

void tim_plotting_method(fit_objects fitted_objects, int ymax, std::string plot_full_path)
{
    // Plotting the data + fit using Tim's BinnedSPlot class

    gPad->SetLogy();

    RooDataHist* roo_data_hist = fitted_objects._roo_data_hist;
    RooAddPdf* total_pdf = (fitted_objects._model)->get_total_model();
    RooRealVar* observable = dynamic_cast<RooRealVar*>((fitted_objects._observable_and_yields)->at(0));

    // Output of make_figure:
    // TCanvas for distribution + residuals, TH1D* for the mass distribution
    // histogram, TH1D* vector for modelling each pdf and another TH1D* for
    // plotting the residuals

    auto [canvas, hdata, histograms, residual_hist] = BinnedSPlot::make_figure(
        *roo_data_hist,
        total_pdf,
        observable
    );

    hdata->GetYaxis()->SetTitleOffset(1.4);
    hdata->SetMinimum(1);
    hdata->SetMaximum(ymax);
    // Generate PullPlot object that contains TCanvas, TPads, dimensions e.t.c
    auto pull_plot = PullPlot(hdata, histograms, 500, 400, residual_hist);
    std::cout << "---------------------------------\n";
    std::cout << "CHI^2: " << fitted_objects._chi_squared << "\n";
    std::cout << "---------------------------------\n";

    pull_plot.top->SetLogy(true);
    pull_plot.top->SaveAs((plot_full_path + ".tex").c_str());
    pull_plot.top->SaveAs((plot_full_path + ".C").c_str());
    pull_plot.top->SaveAs((plot_full_path + ".svg").c_str());
}

void fit_and_plot_with_tim_method(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::string plot_full_path,
    std::string unique_name_addon
)
{
    // This function generates the fit objects and then plugs them into Tim's
    // plotting function

    std::vector<std::vector<std::string>> data_properties, combined_data_properties, mc_properties,
        combined_mc_properties;

    collect_split_collated_data(
        generic_inputs,
        tmva_info,
        data_properties,
        combined_data_properties,
        mc_properties,
        combined_mc_properties
    );

    fit_objects fitted_objects = generate_and_fit_model(generic_inputs, tmva_info, unique_name_addon);

    std::vector<std::string> observable_strings = generic_inputs.get_observable_strings();

    RooRealVar* observable = dynamic_cast<RooRealVar*>((fitted_objects._observable_and_yields)->at(0));

    // Without this line the plot just doesn't work
    observable->setBins(std::stoi(observable_strings[4]));
    int ymax = std::stoi(observable_strings[7]);

    // Plotting and saving fit + data plot
    tim_plotting_method(fitted_objects, ymax, plot_full_path);
    // Deleting fit model
    // fitted_objects.delete_fit();
}

double max_bin_height(RooDataHist* roo_data_hist)
{
    // Getting ymax for plotting

    double max_bin_height{0.0};

    for (int i{0}; i < roo_data_hist->numEntries(); ++i)
    {
        double content = roo_data_hist->weight(i);

        if (content > max_bin_height)
        {
            max_bin_height = content;
        }
    }

    return max_bin_height;
}

void fit_and_plot_with_my_method(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::string plot_full_path,
    std::string unique_name_addon
)
{
    // This function generates the fit objects and then plugs them into my
    // plotting function

    std::vector<std::vector<std::string>> data_properties, combined_data_properties, mc_properties,
        combined_mc_properties;

    collect_split_collated_data(
        generic_inputs,
        tmva_info,
        data_properties,
        combined_data_properties,
        mc_properties,
        combined_mc_properties
    );

    fit_objects fitted_objects = generate_and_fit_model(generic_inputs, tmva_info, unique_name_addon);

    std::vector<std::string> observable_strings = generic_inputs.get_observable_strings();

    RooRealVar* observable = dynamic_cast<RooRealVar*>((fitted_objects._observable_and_yields)->at(0));

    // Without this line the plot just doesn't work
    observable->setBins(std::stoi(observable_strings[4]));
    int ymax = std::stoi(observable_strings[7]);
    int no_split_or_positive_negative{0};
    if (plot_full_path.find("Positive") != std::string::npos)
    {
        no_split_or_positive_negative = 1;
    }
    else if (plot_full_path.find("Negative") != std::string::npos)
    {
        no_split_or_positive_negative = 2;
    }

    TCanvas* canvas = new TCanvas("canvas", "canvas", 2560, 1440);
    plot_on_canvas(fitted_objects, ymax, generic_inputs, canvas, no_split_or_positive_negative);
    // canvas->Update();
    canvas->SaveAs((plot_full_path + ".tex").c_str());
    canvas->SaveAs((plot_full_path + ".C").c_str());
    canvas->SaveAs((plot_full_path + ".svg").c_str());
}

std::string generate_plot_filename(input_data generic_inputs)
{
    // Formulating the plot filename automatically from the cut string,
    // plot files directory and observable name.

    std::string cut_string = generic_inputs.get_cut_string();
    if (cut_string.length() > 100)
    {
        cut_string = cut_string.substr(0, 100);
    }
    std::string plot_dir = generic_inputs.get_plot_directory();
    std::vector<std::string> observable_strings = generic_inputs.get_observable_strings();
    std::string cut_no_spaces = "";

    if (cut_string.compare("true") != 0)
    {
        cut_no_spaces = "_" + cut_string;
        cut_no_spaces.erase(std::remove(cut_no_spaces.begin(), cut_no_spaces.end(), ' '), cut_no_spaces.end());
        boost::replace_all(cut_no_spaces, "<", "_lessthan_");
        boost::replace_all(cut_no_spaces, ">", "_greaterthan_");
        boost::replace_all(cut_no_spaces, "&&", "_and_");
        boost::replace_all(cut_no_spaces, ".", "point");
    }

    return (plot_dir + observable_strings[0] + cut_no_spaces + "_fit");
}

void name_file_and_plot(input_data generic_inputs, tmva_objects tmva_info, std::string unique_name_addon)
{
    // Generate input and output filenames for fit/plot function,
    // then execute this function

    std::string plot_save = generate_plot_filename(generic_inputs);

    if (generic_inputs.get_plot_method())
    {
        fit_and_plot_with_tim_method(generic_inputs, tmva_info, plot_save, unique_name_addon);
    }
    else
    {
        fit_and_plot_with_my_method(generic_inputs, tmva_info, plot_save, unique_name_addon);
    }
}
