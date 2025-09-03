// This script uses the model generation and fitting functions from
// signal_plot_toolkit to generate signal, background and total yield
// values as well as a signal signifiance calculation.

#include "signal_plot_toolkit.h"
#include "split_by_year_and_polarity.h"
#include "tmva_operations.h"

using namespace ROOT::RDF;

std::string
cut_string_generate(std::string cut_variable, double cut_value, std::string inequality_symbol, std::string additional_cuts)
{
    // This function generates the cut string for .Filter() from a set of
    // numerical (cut value) and string inputs (cut variable, e.g, p1_PT,
    // and inequality symbol, e.g, < or > or <=.). It also defines the
    // range of values for the observable, so it can be the same range
    // as the fitting function (gauss_exp...)

    std::ostringstream cut_condition;

    std::string add_on_cuts = additional_cuts == "true" ? "" : (" && " + additional_cuts);

    cut_condition << cut_variable << " " << inequality_symbol << " " << cut_value << add_on_cuts;

    // Converting to string for output
    std::string cut_string = cut_condition.str();

    return cut_string;
}

std::vector<double> prepare_cuts(double cut_start, double cut_stop, int number_of_cuts)
{
    // This function prepares the cut_vector to store a certain range of cuts
    // for the yield calculations.

    std::vector<double> cut_vector;
    // Establishing cut range to be appended to cut_vector
    double cut_step = (cut_stop - cut_start) / number_of_cuts;
    double cut_append = cut_start;

    // Loop for filling cut_vector with cuts and unfiltered_data with
    // unfiltered data nodes
    for (int i = 0; i < number_of_cuts; i++)
    {
        cut_vector.push_back(cut_append);
        cut_append += cut_step;
    }

    return cut_vector;
}

fit_results generate_results(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::vector<double> cut_vector,
    std::string cut_variable,
    std::string inequality_symbol
)
{
    // This function calculates the total yield, signal and background
    // efficiencies, and signal significance ratios for a certain range
    // of cuts contained within cut_vector.

    std::string cut_string, cut_string_initial;

    std::vector<double> signal_efficiency_results, background_efficiency_results;
    std::vector<fit_objects> fitted_object_results;
    std::vector<yield_outputs> yield_output_results;

    // Calculating pre-cut S and B yield values
    cut_string_initial = generic_inputs.get_cut_string();

    // No MVA cut
    std::string generic_cut = generate_selection(tmva_info, generic_inputs._mc_or_rd, false);
    // generic_inputs.set_cut_string(generic_cut);
    generic_inputs.set_cut_string("true");

    collect_all_ntuple_paths(generic_inputs, tmva_info);

    std::vector<std::string> files = generic_inputs._mc_or_rd ? generic_inputs._mc_ntuple_paths
                                                              : generic_inputs._rd_ntuple_paths;
    ROOT::RDataFrame rdf(generic_inputs._decay_tree, files);
    ROOT::RDF::RNode* rnode = new ROOT::RDF::RNode(rdf.Filter(generic_cut));

    if (cut_variable.compare(tmva_info._mva_name) == 0)
    {
        *rnode = apply_mva(tmva_info, *rnode, tmva_info._mva_name);
    }

    // Keep refitting the same pdf in this model rather than making a new one
    fit_objects initial_fitted_objects = generate_and_fit_model(generic_inputs, tmva_info, "_prelim", rnode);

    yield_outputs initial_yield_results = yield_calculations(generic_inputs, initial_fitted_objects);

    int pre_cut_signal = initial_yield_results._total_signal_yield;
    int pre_cut_background = initial_yield_results._total_background_yield;

    // Deleting initial model for fresh fit
    initial_fitted_objects.delete_fit();

    for (unsigned i = 0; i < cut_vector.size(); i++)
    {
        cut_string = cut_string_generate(cut_variable, cut_vector[i], inequality_symbol);
        generic_inputs.set_cut_string(cut_string);

        // Temp result variables
        int post_cut_signal, post_cut_background;
        double signal_efficiency, background_efficiency;
        std::string unique_name_addon = std::to_string(i);

        // Obtain fit results
        fit_objects fitted_objects = generate_and_fit_model(generic_inputs, tmva_info, unique_name_addon, rnode);
        // Obtain all post-cut yield results
        yield_outputs yield_results = yield_calculations(generic_inputs, fitted_objects);

        post_cut_signal = yield_results._total_signal_yield;
        post_cut_background = yield_results._total_background_yield;

        // Calculate efficiencies
        signal_efficiency = double(post_cut_signal) / double(pre_cut_signal);

        // Avoid 0/0 calculation
        if (generic_inputs.get_mc_or_rd())
        {
            background_efficiency = 0;
        }
        else
        {
            background_efficiency = double(post_cut_background) / double(pre_cut_background);
        }

        // Saving results
        signal_efficiency_results.push_back(signal_efficiency);
        background_efficiency_results.push_back(background_efficiency);
        fitted_object_results.push_back(fitted_objects);
        yield_output_results.push_back(yield_results);

        // Deleting model for fresh fit on next loop
        fitted_objects.delete_fit();
    }

    // Reset cut string input
    generic_inputs.set_cut_string(cut_string_initial);

    // Return vector containing each result vector
    double_vectors efficiency_results = {signal_efficiency_results, background_efficiency_results};

    fit_results fit_outputs(yield_output_results, fitted_object_results, efficiency_results);

    return fit_outputs;
}

void plot_yield_vs_cut(
    std::vector<std::string> plot_strings,
    std::vector<double> cut_vector,
    std::vector<double> results,
    int data_generation_count,
    int iterator,
    TMultiGraph* multigraph,
    TCanvas* plot_canvas
)
{
    // Plotting one of the yield result vectors against the specified cut
    // variable. Includes automatic label generation.

    std::string data_type, cut_variable, cut_unit, plot_dir, cut_axis_title_string, legend_title,
        image_prefix, graph_title, y_axis_label;

    data_type = plot_strings[0];
    cut_variable = plot_strings[1];
    cut_unit = plot_strings[2];
    plot_dir = plot_strings[3];
    cut_axis_title_string = plot_strings[4];
    legend_title = plot_strings[5];
    image_prefix = plot_strings[6];
    graph_title = plot_strings[7];
    y_axis_label = plot_strings[8];


    // Generating labels
    std::ostringstream legend_title_ss, graph_name_ss;

    legend_title_ss << legend_title << " (" << data_type << ") for " << cut_variable;

    std::string legend_title_string = legend_title_ss.str();
    const char* legend_title_cc = legend_title_string.c_str();

    graph_name_ss << "calc_vs_cuton_" << cut_variable << "_" << data_type;

    const std::string graph_name_string = graph_name_ss.str();
    const char* graph_name = graph_name_string.c_str();

    TGraph* results_graph = new TGraph(cut_vector.size(), cut_vector.data(), results.data());

    results_graph->SetName(graph_name);
    results_graph->SetTitle(legend_title_cc);

    if (iterator == data_generation_count - 1)
    {
        results_graph->SetLineColor(kGreen + 3);
    }

    else
    {
        results_graph->SetLineColor(kBlue);
    }

    // Drawing plots
    multigraph->Add(results_graph);

    if (iterator == data_generation_count - 1)
    {
        std::ostringstream graph_image_ss;
        // Image name

        std::string graph_image_string = plot_dir + image_prefix + "_" + cut_variable;

        std::ostringstream global_title_ss, mg_title_ss;
        global_title_ss << graph_title << " For Variable " << cut_variable << " (" << cut_unit << ") ";

        std::string global_title_string = global_title_ss.str();
        mg_title_ss << global_title_string << ";" << cut_axis_title_string << ";" << y_axis_label;

        std::string mg_title_string = mg_title_ss.str();
        const char* mg_title = mg_title_string.c_str();
        // Appending titles
        multigraph->SetTitle(mg_title);

        multigraph->Draw("AC");
        plot_canvas->BuildLegend();
        plot_canvas->SaveAs((graph_image_string + ".tex").c_str());
        plot_canvas->SaveAs((graph_image_string + ".C").c_str());
        plot_canvas->SaveAs((graph_image_string + ".svg").c_str());
    }
}

void manage_prints_and_plots(
    input_data generic_inputs,
    int number_of_cuts,
    std::vector<std::string> input_strings,
    std::vector<double> cut_vector,
    fit_results fit_outputs,
    std::vector<bool> yield_plot_selections,
    std::vector<TCanvas*> plot_canvases,
    std::vector<TMultiGraph*> multigraphs,
    int iterator,
    int data_generation_count
)
{
    // Print all relevant results and plots them
    // against the specified cut variable over a certain range. Plots
    // are saved to a user-specified directory.

    std::string cut_variable, inequality_symbol, cut_unit, plot_dir;

    cut_variable = input_strings[0];
    inequality_symbol = input_strings[1];
    cut_unit = input_strings[2];
    plot_dir = input_strings[3];

    std::string data_type;
    std::string side_note;

    bool mc_or_rd = generic_inputs.get_mc_or_rd();

    if (mc_or_rd)
    {
        data_type = "MC";
        side_note = "(Background efficiency and S/((S+B)^0.5)) are zero if no"
                    " background exists for MC)\n\n";
    }

    else
    {
        data_type = "RD";
        side_note = "\n\n";
    }

    std::cout << "\n";
    std::cout << "\nPrinting results for " << data_type << ": \n" << side_note;

    std::vector<int> signal_yield_results, background_yield_results;
    std::vector<double> signal_efficiency_results, background_efficiency_results, total_yield_results,
        signal_significance_results, sigyield_over_error_results, chi_squared_results;
    std::vector<RooFitResult*> roofit_results;

    signal_efficiency_results = fit_outputs._efficiency_results[0];
    background_efficiency_results = fit_outputs._efficiency_results[1];

    std::string cut_string;

    // Extracting remaining results and printing everything.
    for (int i{0}; i < number_of_cuts; i++)
    {
        // Saving non-efficiency results to vectors
        signal_significance_results.push_back((fit_outputs._yield_results[i])._significance);
        sigyield_over_error_results.push_back((fit_outputs._yield_results[i])._sigyield_over_error);
        total_yield_results.push_back((fit_outputs._yield_results[i])._total_yield);
        // These may be needed in the future
        chi_squared_results.push_back((fit_outputs._fit_object_results[i])._chi_squared);
        roofit_results.push_back((fit_outputs._fit_object_results[i])._fit_result);


        // Generate cut string to support the printing of results for
        // a certain cut
        cut_string = cut_string_generate(cut_variable, cut_vector[i], inequality_symbol);

        std::cout << "\n\n-----------------------------------------------------\n";
        std::cout << "\nRESULTS FOR POST-CUT FIT AFTER APPLYING CUT-STRING: " << cut_string << "\n**********\n";

        std::cout << "Full Range Yield Results:\n";
        std::cout << "Post Cut Signal Yield: " << (fit_outputs._yield_results[i])._total_signal_yield << "\n";
        std::cout << "Post Cut Background Yield: " << (fit_outputs._yield_results[i])._total_background_yield
                  << "\n";
        std::cout << "Post Cut Total Yield: " << total_yield_results[i] << "\n";
        std::cout << "**********\n";

        std::cout << "Efficiency, FoM, and Goodness-of-Fit Results:\n";
        std::cout << "Signal and Background efficiency (Seff | Beff): " << signal_efficiency_results[i]
                  << " | " << background_efficiency_results[i] << "\n";

        std::cout << "Signal Significance: " << signal_significance_results[i] << "\n";
        std::cout << "Signal Yield Over Error: " << sigyield_over_error_results[i] << "\n";
        std::cout << "Chi-Squared/ndf: " << chi_squared_results[i] << "\n";
        std::cout << "Fit Result: ";
        roofit_results[i]->printValue(std::cout);
        std::cout << "\n";
    }

    std::cout << "\n";

    // Generating X axis title for all graphs
    std::string cut_axis_title_string = cut_variable + " " + inequality_symbol + " Cut Value (" + cut_unit
                                        + ") ";

    double_vectors results_vectors = {
        signal_efficiency_results,
        background_efficiency_results,
        total_yield_results,
        signal_significance_results,
        sigyield_over_error_results,
        chi_squared_results
    };
    std::vector<std::string> plot_strings, legend_titles, image_prefixes, graph_titles, y_axis_labels;

    plot_strings = {data_type, cut_variable, cut_unit, plot_dir, cut_axis_title_string, "", "", "", ""};
    legend_titles = {
        "S Eff vs. Cut",
        "B Eff vs. Cut",
        "Total Yield vs. Cut",
        "S/((S+B)^0.5)) vs. Cut",
        "S/Serr vs. Cut",
        "Chi^2 vs. Cut"
    };
    image_prefixes = {
        "sig_eff_vs_cuton",
        "back_eff_vs_cuton",
        "yield_vs_cuton",
        "signal_significance_vs_cuton",
        "sigyield_over_error_vs_cuton",
        "chisquared_vs_cuton"
    };
    graph_titles = {
        "Plot of Signal Efficiency vs. Cut Value",
        "Plot of Background Efficiency vs. Cut Value",
        "Plot of Total Yield vs. Cut Value",
        "Plot of Signal Significance vs. Cut Value",
        "Plot of Statistical Signal Significance",
        "Plot of Reduced Chi-Squared vs. Cut Value"
    };
    y_axis_labels =
        {"Signal Efficiency", "Background Efficiency", "Total Yield", "S/((S+B)^0.5))", "S/Serr", "Chi^2"};

    for (unsigned i{0}; i < yield_plot_selections.size(); i++)
    {
        // If plot boolean is activated and we are not plotting MC for
        // background eff, signal significance and sig/sigerr
        // (since that doesn't make sense), go ahead with plotting.
        if (yield_plot_selections[i] && !((i == 1 || i == 3 || i == 4) && generic_inputs.get_mc_or_rd()))
        {
            // Important line -> Make sure plot is on the correct canvas
            plot_canvases[i]->cd();
            plot_canvases[i]->SetGrid();
            plot_strings[5] = legend_titles[i];
            plot_strings[6] = image_prefixes[i];
            plot_strings[7] = graph_titles[i];
            plot_strings[8] = y_axis_labels[i];
            plot_canvases[i]->SetName(graph_titles[i].c_str());

            plot_yield_vs_cut(
                plot_strings,
                cut_vector,
                results_vectors[i],
                data_generation_count,
                iterator,
                multigraphs[i],
                plot_canvases[i]
            );
        }
    }
}

void calculate_and_plot_yield_vs_cut(input_data generic_inputs, tmva_objects tmva_info)
{
    // This function prepares the cut_vector before filling result
    // vectors with calculations of the following quantities: yield,
    // signal and background efficiency, S/((S+B)^0.5)), S/Serr and Chi^2/N-1.
    // It then plots the result vectors
    // against the corresponding cuts from cut_vector.

    std::string cut_variable, inequality_symbol, cut_unit, sim_background;

    double cut_start = tmva_info._cut_start;
    double cut_stop = tmva_info._cut_stop;
    int number_of_cuts = tmva_info._number_of_cuts;
    std::vector<bool> yield_plot_selections = tmva_info._yield_plot_booleans;
    std::vector<std::string> cut_info = tmva_info._cut_info;


    cut_variable = cut_info[0];
    inequality_symbol = cut_info[1];
    cut_unit = cut_info[2];
    sim_background = cut_info[3];

    int data_generation_count;

    // Plot both MC and data on same canvases
    if (generic_inputs.get_plot_mc_and_data())
    {
        data_generation_count = 2;
        // Just plot whichever is specified (singular)
    }
    else
    {
        data_generation_count = 1;
    }

    std::vector<TMultiGraph*> multigraphs;
    std::vector<TCanvas*> plot_canvases;

    for (int i{0}; i < 6; i++)
    {
        multigraphs.push_back(new TMultiGraph(("multigraph " + std::to_string(i)).c_str(), "Multigraph"));
        plot_canvases.push_back(
            new TCanvas(("Canvas " + std::to_string(i)).c_str(), "Canvas for multigraph", 200, 10, 700, 500)
        );
    }

    std::string plot_dir = generic_inputs.get_plot_directory();
    std::vector<std::string> input_strings = {cut_variable, inequality_symbol, cut_unit, plot_dir};

    // Looping over MC and/or RD (depending on mc_or_rd and
    // data_generation_count)
    std::cout << "Data generation count: " << data_generation_count << "\n\n\n";
    for (int i = 0; i < data_generation_count; i++)
    {
        if (i > 0)
        {
            // Clearing result vectors and flipping mc_or_rd boolean
            // for second iteration
            bool mc_or_rd = generic_inputs._mc_or_rd;
            generic_inputs._mc_or_rd = !mc_or_rd;
        }

        // Does what is says on the tin
        std::vector<double> cut_vector = prepare_cuts(cut_start, cut_stop, number_of_cuts);

        // Filling result vectors with results
        fit_results fit_outputs = generate_results(
            generic_inputs,
            tmva_info,
            cut_vector,
            cut_variable,
            inequality_symbol
        );

        manage_prints_and_plots(
            generic_inputs,
            number_of_cuts,
            input_strings,
            cut_vector,
            fit_outputs,
            yield_plot_selections,
            plot_canvases,
            multigraphs,
            i,
            data_generation_count
        );
    }
}

void plot_raw_mass_dist(input_data generic_inputs, tmva_objects tmva_info, std::string title, std::string filter_string)
{
    ROOT::RDF::RNode node = generate_node(generic_inputs, tmva_info).Filter(filter_string);
    std::cout << "Total events for " << title << " " << *(node.Count()) << "\n";

    // std::cout << "Merged count: " << *(node.Count()) << "\n";

    // std::vector<std::string> cols = node.GetColumnNames();

    // std::cout << "Merged columns: \n";
    // for (std::string column: cols) {
    // 	std::cout << column << " ";
    // }
    // std::cout << "\n";

    TCanvas* canvas = new TCanvas(title.c_str(), title.c_str(), 2560, 1440);
    canvas->cd();

    int max_range = generic_inputs._mc_or_rd ? 85000 : 25000;
    gStyle->SetTitleSize(0.085, "xyz");
    gStyle->SetLabelSize(0.075, "xyz");
    gStyle->SetOptStat(0);
    double title_size{0.085};
    double label_size{0.075};

    TH1D* mass_dist = generate_histogram(node, generic_inputs);
    mass_dist->SetLineWidth(2);
    mass_dist->GetYaxis()->SetTitle("Entries");
    mass_dist->GetXaxis()->SetTitle("Mass (MeV)");
    mass_dist->GetYaxis()->SetRangeUser(1, max_range);
    mass_dist->Draw();
    mass_dist->GetXaxis()->SetTitleSize(title_size);
    mass_dist->GetYaxis()->SetTitleSize(title_size);
    mass_dist->GetXaxis()->SetLabelSize(label_size);
    mass_dist->GetYaxis()->SetLabelSize(label_size);
    mass_dist->GetXaxis()->SetTitleOffset(1.2);
    mass_dist->GetYaxis()->SetTitleOffset(1.3);
    mass_dist->GetXaxis()->SetNdivisions(510);
    mass_dist->GetYaxis()->SetNdivisions(510);


    canvas->Modified();
    canvas->Update();
    canvas->SaveAs((generic_inputs._plot_dir + title + "_distribution.tex").c_str());
    canvas->SaveAs((generic_inputs._plot_dir + title + "_distribution.C").c_str());
    canvas->SaveAs((generic_inputs._plot_dir + title + "_distribution.svg").c_str());
}

void make_raw_mass_dist_plots(input_data generic_inputs, tmva_objects tmva_info)
{
    // Plot mass distributions of different selections of the data

    // int sum{0};
    // for (std::string path: generic_inputs._rd_ntuple_paths) {
    // 	ROOT::RDataFrame rdf(generic_inputs._decay_tree, path.c_str());
    // 	sum += *(rdf.Count());
    // }

    // std::cout << "Total number of events in the individual ntuples: "
    // << sum << "\n";
    collect_all_ntuple_paths(generic_inputs, tmva_info);

    generic_inputs._observable_strings[7] = "85000";
    generic_inputs._mc_or_rd = true;

    plot_raw_mass_dist(generic_inputs, tmva_info, "raw_mc", "true");

    generic_inputs._observable_strings[7] = "25000";
    generic_inputs._mc_or_rd = false;

    plot_raw_mass_dist(generic_inputs, tmva_info, "raw_data", "true");

    std::string preselection = "Ds_M < 1983.34 && Ds_M > 1953.34 && Dm_M < 1884.65 && Dm_M > 1854.65 && "
                               "B0_DTF_CHI2 > 0 && "
                               // "z1_PIDK > 4 && z2_PIDK < 4 && z3_PIDK < 4 && p1_PIDK > 4 && p2_PIDK > 4 "
                               // "&& p3_PIDK < 4
                               "B0_IPCHI2_OWNPV < 15";

    generic_inputs._observable_strings[7] = "85000";
    generic_inputs._mc_or_rd = true;

    plot_raw_mass_dist(generic_inputs, tmva_info, "preselected_mc", preselection + " && B0_BKGCAT == 0");

    generic_inputs._observable_strings[7] = "25000";
    generic_inputs._mc_or_rd = false;

    plot_raw_mass_dist(generic_inputs, tmva_info, "preselected_data", preselection);

    std::vector<std::vector<std::string>> data_properties, data_combined_properties, mc_properties,
        mc_combined_properties;

    collect_split_collated_data(
        generic_inputs,
        tmva_info,
        data_properties,
        data_combined_properties,
        mc_properties,
        mc_combined_properties
    );

    generic_inputs._observable_strings[7] = "85000";
    generic_inputs._mc_or_rd = true;

    plot_raw_mass_dist(generic_inputs, tmva_info, "selected_mc", "true");

    generic_inputs._observable_strings[7] = "25000";
    generic_inputs._mc_or_rd = false;

    plot_raw_mass_dist(generic_inputs, tmva_info, "selected_data", "true");
}

// std::string preselection  + " && B0_BKGCAT == 0"=
// "B0_DTF_CHI2 > 0 && Ds_M < 1983.34 && Ds_M > 1953.34 && "
// "Dm_M < 1884.65 && Dm_M > 1854.65 && B0_IPCHI2_OWNPV < 15 && "
// "(B0_L0HadronDecision_TOS == 1 || B0_L0Global_TIS == 1) && "
// "(B0_Hlt1TrackAllL0Decision_TOS == 1 || B0_Hlt1TrackMVADecision_TOS == 1)"
// " && (B0_Hlt2Topo2BodyDecision_TOS == 1 || "
// "B0_Hlt2Topo3BodyDecision_TOS == 1 || "
// "B0_Hlt2Topo4BodyDecision_TOS == 1 || "
// "B0_Hlt2Topo2BodyBBDTDecision_TOS == 1 || "
// "B0_Hlt2Topo3BodyBBDTDecision_TOS == 1 || "
// "B0_Hlt2Topo4BodyBBDTDecision_TOS == 1) && "
// "z1_PIDK > 8 && z2_PIDK < 0 && "
// "z3_PIDK < 0 && p1_PIDK > 8 && p2_PIDK > 8 && p3_PIDK < 0";
