#include "pidk_significance_scan.h"

#include "fit_results.h"
#include "meson_models.h"
#include "signal_plot_toolkit.h"
#include "split_by_year_and_polarity.h"
#include "tmva_operations.h"

void generate_2d_pidk_significance_scan(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::vector<double> first_inputs,
    std::vector<double> second_inputs,
    std::string folder_name,
    std::string axes,
    std::string axis1,
    std::string axis2,
    bool cut_on_pion,
    bool cut_on_mva,
    std::string original_rd_cut_string
)
{
    // Obtain pidk yield data from two input vectors. Always input kaon pidk
    // cuts in first_inputs slot, unless both inputs are kaon pidk vals,
    // then it doesn't matter - put them in first_inputs *and* second_inputs

    std::vector<std::vector<std::string>> data_properties, data_combined_properties, mc_properties,
        mc_combined_properties;

    generic_inputs._data_collection_option = 4;
    collect_split_collated_data(
        generic_inputs,
        tmva_info,
        data_properties,
        data_combined_properties,
        mc_properties,
        mc_combined_properties
    );

    // collect_all_ntuple_paths(generic_inputs, tmva_info);

    // Fixing optimal selection
    tmva_info._preselection_only = false;

    std::string_view decay_path = generic_inputs.get_path(false, true);
    ROOT::RDataFrame dataframe(decay_path, generic_inputs._rd_ntuple_paths);

    ROOT::RDF::RNode rnode_lvalue = dataframe.Filter("true");
    rnode_lvalue = apply_mva(tmva_info, rnode_lvalue, tmva_info._mva_name);

    std::string prelim_selection = tmva_info._mass_dtf_ipchi2_req + " && " + tmva_info._trigger_req;

    ROOT::RDF::RNode* rnode = new ROOT::RDF::RNode(rnode_lvalue.Filter(prelim_selection));

    // Calculating pre-cut S and B yield values
    generic_inputs.set_cut_string("true");

    // Keep refitting the same pdf in this model rather than making a new one
    fit_objects initial_fitted_objects = generate_and_fit_model(generic_inputs, tmva_info, "_prelim", rnode);

    yield_outputs initial_yield_results = yield_calculations(generic_inputs, initial_fitted_objects);

    int pre_cut_signal = initial_yield_results._total_signal_yield;
    int pre_cut_background = initial_yield_results._total_background_yield;

    // Deleting initial model for fresh fit
    initial_fitted_objects.delete_fit();

    int num_results = (int) (first_inputs.size() * second_inputs.size());
    std::vector<double> first_saved_inputs(num_results, 0);
    std::vector<double> second_saved_inputs(num_results, 0);
    std::vector<double> signal_efficiency_results(num_results, 0);

    std::vector<double> background_efficiency_results(num_results, 0);
    std::vector<fit_objects> fitted_object_results(num_results, fit_objects());
    std::vector<yield_outputs> yield_output_results(num_results, yield_outputs());
    std::vector<std::string> cut_strings(num_results, "");

    std::string pion_cut = "0";
    std::vector<std::string> ds_kaon_tracks = {"p1", "p2"};
    std::string dm_kaon_track = "z1";
    std::vector<std::string> pion_tracks = {"p3", "z2", "z3"};
    std::vector<std::string> kaon_tracks = {"p1", "p2", "z1"};

    // #pragma omp parallel for collapse(2)
    for (unsigned i = 0; i < first_inputs.size(); i++)
    {
        for (unsigned j = 0; j < second_inputs.size(); j++)
        {
            int result_index = (int) i * second_inputs.size() + j;
            first_saved_inputs[result_index] = first_inputs[i];
            second_saved_inputs[result_index] = second_inputs[j];

            std::string pidk_cut;
            for (unsigned k{0}; k < pion_tracks.size(); k++)
            {
                if (cut_on_pion)
                {
                    pidk_cut += pion_tracks[k] + "_PIDK < " + std::to_string(second_inputs[j]) + " && ";
                }
                else
                {
                    pidk_cut += pion_tracks[k] + "_PIDK < " + pion_cut + " && ";
                }
            }

            if (!cut_on_pion && !cut_on_mva)
            {
                pidk_cut += ds_kaon_tracks[0] + "_PIDK > " + std::to_string(first_inputs[i]) + " && ";
                pidk_cut += ds_kaon_tracks[1] + "_PIDK > " + std::to_string(first_inputs[i]) + " && ";
                pidk_cut += dm_kaon_track + "_PIDK > " + std::to_string(second_inputs[j]);
            }
            else if (cut_on_mva || cut_on_pion)
            {
                for (unsigned k{0}; k < kaon_tracks.size(); k++)
                {
                    pidk_cut += kaon_tracks[k] + "_PIDK > " + std::to_string(first_inputs[i]) + " && ";
                }

                pidk_cut.erase(pidk_cut.size() - 5, pidk_cut.size() - 1);
            }

            std::string mva_cut = "";

            if (cut_on_mva)
            {
                mva_cut = " && " + tmva_info._mva_name + " > " + second_inputs[j];
            }
            std::string cut_set = original_rd_cut_string + " && " + pidk_cut + mva_cut;

            generic_inputs.set_cut_string(cut_set);

            cut_strings[result_index] = cut_set;

            // Temp result variables
            int post_cut_signal, post_cut_background;
            double signal_efficiency, background_efficiency;
            std::string unique_name_addon = std::to_string(result_index);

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
            signal_efficiency_results[result_index] = signal_efficiency;
            background_efficiency_results[result_index] = background_efficiency;
            fitted_object_results[result_index] = fitted_objects;
            yield_output_results[result_index] = yield_results;

            // Deleting model for fresh fit on next loop
            fitted_objects.delete_fit();
        }
    }

    double_vectors efficiency_results = {signal_efficiency_results, background_efficiency_results};

    fit_results fit_outputs(yield_output_results, fitted_object_results, efficiency_results);

    std::vector<int> signal_yield_results, background_yield_results;
    std::vector<double> total_yield_results, signal_significance_results, sigyield_over_error_results,
        chi_squared_results;

    std::vector<RooFitResult*> roofit_results;

    for (unsigned i{0}; i < yield_output_results.size(); i++)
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
        std::cout << "\n\n-----------------------------------------------------"
                     "\n";
        std::cout << "\nRESULTS FOR POST-CUT FIT AFTER APPLYING CUT-STRING: " << cut_strings[i]
                  << "\n**********\n";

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

    std::string canvas_dir = generic_inputs.get_plot_directory() + folder_name + "/";
    std::filesystem::create_directories(canvas_dir.c_str());

    TCanvas* canvas = new TCanvas(
        "sig_significance_plot",
        ("Signal Significance vs. " + axes).c_str(),
        0,
        0,
        600,
        300
    );
    canvas->cd();


    TGraph2D* signal_significance = new TGraph2D(
        (int) signal_significance_results.size(),
        &first_saved_inputs[0],
        &second_saved_inputs[0],
        &signal_significance_results[0]
    );

    TH2* histogram = signal_significance->GetHistogram();
    histogram->GetXaxis()->SetTitle(axis1.c_str());
    histogram->GetXaxis()->SetTitleOffset(1.75);
    histogram->GetYaxis()->SetTitle(axis2.c_str());
    histogram->GetYaxis()->SetTitleOffset(1.95);
    histogram->GetZaxis()->SetTitle("S/Sqrt(S+B)");
    histogram->GetZaxis()->SetTitleOffset(-0.3);

    histogram->Draw("surf1");
    boost::replace_all(axes, " ", "_");
    boost::algorithm::to_lower(axes);

    canvas->SaveAs((canvas_dir + "signal_significance_vs_" + axes + ".tex").c_str());
    canvas->SaveAs((canvas_dir + "signal_significance_vs_" + axes + ".pdf").c_str());
    canvas->SaveAs((canvas_dir + "signal_significance_vs_" + axes + ".C").c_str());
    canvas->SaveAs((canvas_dir + "signal_significance_vs_" + axes + ".svg").c_str());
}

void cut_pidk_at_fixed_mva(input_data generic_inputs, tmva_objects tmva_info)
{
    // Plotting S and B yield statistics at fixed MLP and varying cuts on PIDK

    std::vector<double> kaon_cuts = prepare_cuts(
        tmva_info._kaon_pidk_minmax[0],
        tmva_info._kaon_pidk_minmax[1],
        15
    );
    std::vector<double> pion_cuts = prepare_cuts(
        tmva_info._pion_pidk_minmax[0],
        tmva_info._pion_pidk_minmax[1],
        15
    );
    // data
    // Include MVA selection
    // PIDK selection option chosen in config file
    std::string original_rd_cut_string = generate_selection(tmva_info, false, true);

    generate_2d_pidk_significance_scan(
        generic_inputs,
        tmva_info,
        kaon_cuts,
        pion_cuts,
        "fixed_mva_pidk_yield_plots",
        "Kaon and Pion PIDK",
        "Kaon PIDK >",
        "Pion PIDK <",
        true,
        false,
        original_rd_cut_string
    );
}

void cut_kaon_pidk_at_fixed_mva(input_data generic_inputs, tmva_objects tmva_info)
{
    // Plot S and B statistics with fixed pion PIDK, fixed MLP and varying
    // kaon PIDK. Kaon PIDK is split into p1, p2, and z1 tracks.

    std::vector<double> kaon_cuts = prepare_cuts(
        tmva_info._kaon_pidk_minmax[0],
        tmva_info._kaon_pidk_minmax[1],
        15
    );
    // Include MVA selection
    // PIDK selection option chosen in config file
    std::string original_rd_cut_string = generate_selection(tmva_info, false, true);

    generate_2d_pidk_significance_scan(
        generic_inputs,
        tmva_info,
        kaon_cuts,
        kaon_cuts,
        "fixed_mva_kaon_pidk_yield_plots",
        "Ds and Dm Kaon PIDK",
        "Ds Kaon PIDK >",
        "Dm PIDK >",
        false,
        false,
        original_rd_cut_string
    );
}

void cut_kaon_pidk_and_mva(input_data generic_inputs, tmva_objects tmva_info)
{
    // Plot signal significance vs PIDK and MVA selection

    std::vector<double> kaon_cuts = prepare_cuts(tmva_info._kaon_pidk_minmax[0], tmva_info._kaon_pidk_minmax[1], 7);
    std::vector<double> mva_cuts = prepare_cuts(0.3, 0.65, 7);
    std::string original_rd_cut_string = tmva_info._mass_dtf_ipchi2_req;

    generate_2d_pidk_significance_scan(
        generic_inputs,
        tmva_info,
        kaon_cuts,
        mva_cuts,
        "floating_mva_pidk_yield_plots",
        "Kaon PIDK and MVA Selection",
        "Kaon PIDK >",
        "MVA >",
        false,
        true,
        original_rd_cut_string
    );
}

void choose_optimal_selection(input_data generic_inputs, tmva_objects tmva_info)
{
    // Choose one of the three scans

    if (generic_inputs._selection_scan_option == 0)
    {
        cut_pidk_at_fixed_mva(generic_inputs, tmva_info);
    }
    else if (generic_inputs._selection_scan_option == 1)
    {
        cut_kaon_pidk_at_fixed_mva(generic_inputs, tmva_info);
    }
    else
    {
        cut_kaon_pidk_and_mva(generic_inputs, tmva_info);
    }
}
