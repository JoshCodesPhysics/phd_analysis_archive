#include "read_config.h"

#include "araw_seed_study.h"
#include "background_plots.h"
#include "collate_ganga_output.h"
#include "fit_results.h"
#include "full_acp_measurement.h"
#include "input_data.h"
#include "kinematic_cross_checks.h"
#include "lzero_asymmetry.h"
#include "pid_asymmetry.h"
#include "pidk_significance_scan.h"
#include "prs_accessories.h"
#include "resampling_systematics.h"
#include "RooHILLdini.h"
#include "signal_background_yield_systematic.h"
#include "signal_plot_toolkit.h"
#include "simultaneous_objects.h"
#include "split_by_year_and_polarity.h"
#include "sweight_fit.h"
#include "tmva_objects.h"
#include "tmva_operations.h"
#include "tmva_training_plots.h"
#include "toy_objects.h"

config_map read_config_file(std::string config_filepath, bool print_inputs)
{
    // This function reads the config file into a map of string keys
    // assigned to string vectors that contain the relevant data in
    // string form. The conversion of these strings to the required
    // data types is performed by other task-specific functions.

    std::vector<std::string> read_lines;
    std::string line{};
    std::ifstream config_file(config_filepath);

    // Store non-commented lines in a vector
    while (getline(config_file, line))
    {
        char first_char = line[0];
        if (first_char != '#')
        {
            read_lines.push_back(line);
        }
    }

    config_map input_map;
    std::vector<std::string> delimited_line, data_vector;
    std::string data_key;

    // Store lines in a map, sorted by keys generated from the first
    // element of the delimited line string
    for (unsigned i = 0; i < read_lines.size(); i++)
    {
        line = read_lines[i];
        boost::split(delimited_line, line, boost::is_any_of(","), boost::token_compress_on);

        data_key = delimited_line[0];
        data_vector = std::vector<std::string>(delimited_line.begin() + 1, delimited_line.end());

        input_map[data_key] = data_vector;

        delimited_line.clear();
        data_vector.clear();
    }

    if (print_inputs)
    {
        std::cout << "\nALL INPUT VARIABLES FROM CONFIG FILE:\n\n";
        for (config_map::const_iterator it = input_map.begin(); it != input_map.end(); ++it)
        {
            data_key = it->first;
            data_vector = it->second;
            std::cout << data_key << ": \n\n";

            for (std::string data : data_vector)
            {
                std::cout << data << "\n";
            }

            std::cout << "\n";
        }
    }

    return input_map;
}

bool string_to_bool(config_map all_inputs, std::string map_key, int map_index)
{
    // Convert map string vector element to bool

    return all_inputs[map_key][map_index] == "true" ? true : false;
}

int string_to_int(config_map all_inputs, std::string map_key, int map_index)
{
    // Convert map string vector element to int

    return std::stoi(all_inputs[map_key][map_index]);
}

double string_to_double(config_map all_inputs, std::string map_key, int map_index)
{
    // Convert map string vector element to double

    return std::stod(all_inputs[map_key][map_index]);
}

template <typename generic_type>
generic_type string_vector_conversion(config_map all_inputs, std::string map_key, int data_type)
{
    // Convert map string vector to bool vector

    generic_type return_values;

    for (unsigned i = 0; i < all_inputs[map_key].size(); i++)
    {
        if (data_type == 0)
        {
            return_values.push_back(string_to_bool(all_inputs, map_key, i));
        }

        else if (data_type == 1)
        {
            return_values.push_back(string_to_int(all_inputs, map_key, i));
        }

        else
        {
            return_values.push_back(string_to_double(all_inputs, map_key, i));
        }
    }

    return return_values;
}

void selection_master(std::string config_filepath, int operation_option, double b0bsacp_fixed[2])
{
    // Imports all inputs from config file and calls the relevant operation
    std::cout << "\nReading config file...\n";
    config_map all_inputs = read_config_file(
        config_filepath,
        false
        // hardcoded print_inputs
    );

    // --------------- Signal Plotting inputs -------------------

    std::string_view rd_path = all_inputs["rd_path"][0];
    std::string_view mc_path = all_inputs["mc_path"][0];
    std::string_view decay_tree = all_inputs["decay_tree"][0];

    bool mc_or_rd = string_to_bool(all_inputs, "mc_or_rd", 0);
    bool b0_or_bs_signal = string_to_bool(all_inputs, "b0_or_bs_signal", 0);

    const std::string plot_dir = all_inputs["plot_dir"][0];
    std::vector<std::string> cut_info = all_inputs["cut_info"];

    std::string sim_background = cut_info[3];

    std::string cut_string_example = all_inputs["cut_string_example"][0];

    std::vector<std::string> observable_strings = all_inputs["observable_strings"];
    std::vector<bool> plot_booleans = string_vector_conversion<std::vector<bool>>(
        all_inputs,
        "plot_booleans",
        0  // Indicating boolean type conversion
    );

    bool plot_observable = string_to_bool(all_inputs, "plot_observable", 0);
    bool plot_mc_and_data = string_to_bool(all_inputs, "plot_mc_and_data", 0);

    int verbose_print = string_to_int(all_inputs, "verbose_int", 0);

    std::vector<bool> yield_plot_selections = string_vector_conversion<std::vector<bool>>(
        all_inputs,
        "yield_plot_selections",
        0
    );

    std::vector<int> starting_yields = string_vector_conversion<std::vector<int>>(all_inputs, "starting_yields", 1);

    std::vector<double> sigma0, mean0, sigma1, mean1, combinatorial_parameters, cruijff_mean_sigmar_limits;

    sigma0 = string_vector_conversion<std::vector<double>>(all_inputs, "sigma0", 2);
    mean0 = string_vector_conversion<std::vector<double>>(all_inputs, "mean0", 2);

    sigma1 = string_vector_conversion<std::vector<double>>(all_inputs, "sigma1", 2);
    mean1 = string_vector_conversion<std::vector<double>>(all_inputs, "mean1", 2);

    combinatorial_parameters = string_vector_conversion<std::vector<double>>(
        all_inputs,
        "combinatorial_parameters",
        2
    );

    double_vectors gaussian0_parameters = {sigma0, mean0};
    double_vectors gaussian1_parameters = {sigma1, mean1};

    cruijff_mean_sigmar_limits = string_vector_conversion<std::vector<double>>(
        all_inputs,
        "cruijff_mean_sigmar_limits",
        2
    );

    std::vector<int> cut_range_values = string_vector_conversion<std::vector<int>>(
        all_inputs,
        "cut_range_values",
        1
    );

    int cut_start = cut_range_values[0];
    int cut_stop = cut_range_values[1];
    int number_of_cuts = cut_range_values[2];

    bool fit_d_or_b = string_to_bool(all_inputs, "fit_d_or_b", 0);

    double peak_min = string_to_double(all_inputs, "peak_min", 0);
    double peak_max = string_to_double(all_inputs, "peak_max", 0);

    bool plot_method = string_to_bool(all_inputs, "plot_method", 0);

    bool parallel_study = string_to_bool(all_inputs, "parallel_study", 0);
    bool skip_residuals = string_to_bool(all_inputs, "skip_residuals", 0);
    bool default_skip_residuals = string_to_bool(all_inputs, "default_skip_residuals", 0);
    // ------------ MVA TRAINING INPUTS ---------------

    TString output_root_dir = all_inputs["output_root_dir"][0];
    TString outfile_name = all_inputs["outfile_name"][0];
    std::string read_method_file = all_inputs["read_method_file"][0];
    std::string variable_input_file = all_inputs["variable_input_file"][0];

    TCut signal_cut = all_inputs["signal_cut"][0].c_str();
    TCut background_cut = all_inputs["background_cut"][0].c_str();

    TString observable = observable_strings[0].c_str();

    TString factory_options = all_inputs["factory_options"][0].c_str();
    TString dataloader_options = all_inputs["dataloader_options"][0].c_str();

    const char* extra_mc_cuts = all_inputs["extra_mc_cuts"][0].c_str();

    double signal_weights = string_to_double(all_inputs, "signal_weights", 0);
    double background_weights = string_to_double(all_inputs, "background_weights", 0);

    std::vector<TString> io_tstrings = {
        TString("/eos/lhcb/user/j/jhorswil/B2DD_data/modified_root_files/B2DD"
                "_Collated_MC_OutputFile.root"),
        TString("/eos/lhcb/user/j/jhorswil/B2DD_data/modified_root_files/B2DD"
                "_Collated_RD_OutputFile.root"),
        // TString(rd_path),
        TString(decay_tree),
        output_root_dir,
        outfile_name,
        factory_options,
        dataloader_options,
        observable
    };

    // ---------------------- MVA APPLICATION INPUTS -----------------------

    std::string snap_output_dir = all_inputs["snap_output_dir"][0];
    std::string weights_file = all_inputs["weights_file"][0];

    std::string mva_name = all_inputs["mva_name"][0];
    std::vector<std::string> columns_for_snapshot = all_inputs["columns_for_snapshot"];

    std::string optimal_cut_string = cut_string_example;

    std::vector<double> kaon_pidk_minmax = string_vector_conversion<std::vector<double>>(
        all_inputs,
        "kaon_pidk_minmax",
        2
    );

    std::vector<double> pion_pidk_minmax = string_vector_conversion<std::vector<double>>(
        all_inputs,
        "pion_pidk_minmax",
        2
    );

    std::string truth_id_selection = all_inputs["truth_id_selection"][0];
    std::string optimal_mva_req = all_inputs["optimal_mva_req"][0];
    std::string mass_dtf_ipchi2_req = all_inputs["mass_dtf_ipchi2_req"][0];
    std::string trigger_req = all_inputs["trigger_req"][0];
    std::string b0_bkg_req = all_inputs["b0_bkg_req"][0];

    std::string optimal_pidk_req = all_inputs["optimal_pidk_req"][0];
    bool include_pidk_req = string_to_bool(all_inputs, "include_pidk_req", 0);
    bool preselection_only = string_to_bool(all_inputs, "preselection_only", 0);
    std::vector<std::string> trained_classifiers = all_inputs["trained_classifiers"];

    // --------------------- CPV FIT INPUTS ----------------------
    int particle_id = string_to_int(all_inputs, "particle_id", 0);

    std::string id_branch = all_inputs["id_branch"][0];

    std::vector<double> acp_params = string_vector_conversion<std::vector<double>>(all_inputs, "acp_params", 2);

    // Include all double and int values required for CPV model generation.
    std::vector<double> starting_yields_converted(starting_yields.begin(), starting_yields.end());
    double_vectors parameter_values = {
        acp_params,
        combinatorial_parameters,
        starting_yields_converted,
        gaussian0_parameters[0],
        gaussian0_parameters[1],
        gaussian1_parameters[0],
        gaussian1_parameters[1],
        cruijff_mean_sigmar_limits
    };

    bool blinded_acp_study = string_to_bool(all_inputs, "blinded_acp_study", 0);
    std::string real_charge_branch = all_inputs["real_charge_branch"][0];
    std::vector<std::string> specific_years = all_inputs["specific_years"];
    std::vector<std::string> specific_polarities = all_inputs["specific_polarities"];

    // --------------------- TOY STUDY INPUTS -----------------------

    int samples = string_to_int(all_inputs, "samples", 0);
    std::vector<double> initial_acp_minmaxres = string_vector_conversion<std::vector<double>>(
        all_inputs,
        "initial_acp_minmaxres",
        2
    );

    // ------------------- ARAW SEEDED STUDY -----------------------

    int new_cb_branches = string_to_int(all_inputs, "new_cb_branches", 0);
    int nbins_seeded = string_to_int(all_inputs, "nbins_seeded", 0);

    // ----------------- PIDGEN/PIDCORR INPUTS --------------------------

    std::string pidgen_tree = all_inputs["pidgen_tree"][0];
    std::string pidgen_suffix = all_inputs["pidgen_suffix"][0];
    std::vector<std::string> pidgen_tracks = all_inputs["pidgen_tracks"];
    std::vector<std::string> pidgen_years = all_inputs["pidgen_years"];
    std::vector<std::string> pidgen_stripping_lines = all_inputs["pidgen_stripping_lines"];
    std::vector<int> pidgen_data_counts = string_vector_conversion<std::vector<int>>(
        all_inputs,
        "pidgen_data_counts",
        2
    );
    std::string mc_path_year_polarity = all_inputs["mc_path_year_polarity"][0];
    std::string rd_path_year_polarity = all_inputs["rd_path_year_polarity"][0];
    std::vector<std::string> pidgen_track_pidcuts = all_inputs["pidgen_track_pidcuts"];

    std::string pidcorr_suffix = all_inputs["pidcorr_suffix"][0];
    bool add_ntracks = string_to_bool(all_inputs, "add_ntracks", 0);


    // ----------- DETECTOR ASYMMETRY INPUTS ------------------
    // Snapshot sweights to split datasets
    bool snap_sweights = string_to_bool(all_inputs, "snap_sweights", 0);
    // Collection split (0) by mag and year, cross check data (1) split by
    // that and also track variable selections, and raw data (2)
    int data_collection_option = string_to_int(all_inputs, "data_collection_option", 0);
    bool multidimensional_cuts = string_to_bool(all_inputs, "multidimensional_cuts", 0);

    // OPTIMAL SELECTION SCAN INPUTS
    int selection_scan_option = string_to_int(all_inputs, "selection_scan_option", 0);

    std::string kpi_asymmetry_output_dir = all_inputs["kpi_asymmetry_output_dir"][0];

    bool cross_check = string_to_bool(all_inputs, "cross_check", 0);

    std::string pidcalib_output = all_inputs["pidcalib_output"][0];
    std::vector<std::string> mc_years = all_inputs["mc_years"];

    bool gbr_kpi_asym = string_to_bool(all_inputs, "gbr_kpi_asym", 0);
    bool gbr_reweighted = string_to_bool(all_inputs, "gbr_reweighted", 0);
    int alternative_kpi = string_to_int(all_inputs, "alternative_kpi", 0);

    std::string lzero_efficiency_dir = all_inputs["lzero_efficiency_dir"][0];

    // --------------- GANGA JOB INPUTS --------------------

    std::string ganga_storage_path = all_inputs["ganga_storage_path"][0];
    std::string ganga_output_dir = all_inputs["ganga_output_dir"][0];
    std::vector<int> magup_job_numbers = string_vector_conversion<std::vector<int>>(
        all_inputs,
        "magup_job_numbers",
        1
    );
    std::vector<int> magdown_job_numbers = string_vector_conversion<std::vector<int>>(
        all_inputs,
        "magdown_job_numbers",
        1
    );

    // ------------------- GENERAL INPUT OBJECTS --------------------

    input_data generic_inputs(
        rd_path,
        mc_path,
        decay_tree,
        variable_input_file,
        plot_dir,
        snap_output_dir,
        sim_background,
        cut_string_example,
        observable_strings,
        mc_or_rd,
        b0_or_bs_signal,
        fit_d_or_b,
        plot_mc_and_data,
        parallel_study,
        verbose_print,
        peak_min,
        peak_max,
        nbins_seeded,
        parameter_values,
        plot_method,
        pidgen_tree,
        pidgen_suffix,
        pidgen_tracks,
        pidgen_years,
        pidgen_stripping_lines,
        pidgen_data_counts,
        mc_path_year_polarity,
        rd_path_year_polarity,
        pidgen_track_pidcuts,
        pidcorr_suffix,
        blinded_acp_study,
        snap_sweights,
        add_ntracks,
        selection_scan_option,
        data_collection_option,
        multidimensional_cuts,
        kpi_asymmetry_output_dir,
        cross_check,
        pidcalib_output,
        ganga_storage_path,
        ganga_output_dir,
        magup_job_numbers,
        magdown_job_numbers,
        gbr_kpi_asym,
        gbr_reweighted,
        alternative_kpi,
        skip_residuals,
        lzero_efficiency_dir,
	default_skip_residuals
    );

    tmva_objects tmva_info(
        cut_start,
        cut_stop,
        number_of_cuts,
        snap_output_dir,
        weights_file,
        columns_for_snapshot,
        cut_info,
        plot_observable,
        yield_plot_selections,
        particle_id,
        new_cb_branches,
        id_branch,
        truth_id_selection,
        kaon_pidk_minmax,
        pion_pidk_minmax,
        mva_name,
        real_charge_branch,
        specific_years,
        specific_polarities,
        mc_years,
        optimal_mva_req,
        mass_dtf_ipchi2_req,
        optimal_pidk_req,
        trigger_req,
        b0_bkg_req,
        include_pidk_req,
        preselection_only,
        trained_classifiers
    );

    // Run the signal_plot_toolkit functions only
    if (operation_option == 0)
    {
        if (plot_observable)
        {
            name_file_and_plot(generic_inputs, tmva_info);
            // If we want to plot the yield calculations vs. cuts, set
            // plot_bool to false
        }
        else
        {
            calculate_and_plot_yield_vs_cut(generic_inputs, tmva_info);
        }

        // Run the tmva_analysis functions only
    }
    else if (operation_option == 1)
    {
        train_methods(
            read_method_file,
            variable_input_file,
            io_tstrings,
            signal_weights,
            background_weights,
            signal_cut,
            background_cut,
            extra_mc_cuts
        );

        // Run the tmva_application functions and supporting
        // signal_plot_toolkit functions
    }
    else if (operation_option == 2)
    {
        cut_mva_classifier(generic_inputs, tmva_info);

        // Simultaneous object operations
    }
    else if (operation_option >= 3 && operation_option <= 5)
    {
        simultaneous_objects* sim_objects = new simultaneous_objects(generic_inputs, tmva_info);

        // Run the cpv fit and supporting signal_plot_toolkit functions
        if (operation_option == 3)
        {
            sim_objects->fit_pdfs(generic_inputs);
            sim_objects->plot_simultaneous(generic_inputs, tmva_info);
            // MC Toy study to study parameter distributions
        }
        else if (operation_option == 4)
        {
            sim_objects->generate_and_plot_toy_mc_study(
                generic_inputs,
                samples,
                true  // hardcoded print toy samples
            );
            // Generate and plot pull distributions for different A_raw starting
            // values
        }
        else if (operation_option == 5)
        {
            sim_objects->pull_variance_width_distribution(
                generic_inputs,
                samples,
                initial_acp_minmaxres,
                b0bsacp_fixed
            );
            if (!generic_inputs.get_parallel_study())
            {
                sim_objects->plot_pull_distributions(generic_inputs);
            }
        }
        // Collect and collate all toy study results generated as individual root
        // files on a condor grid job
    }
    else if (operation_option == 6)
    {
        collate_parallel_results(generic_inputs);
        // Generate and plot A_raw distributions for different starting seeds
        // when generating random CB ID branches (slightly different average
        // p3_ID_CB value for each branch)
    }
    else if (operation_option == 7)
    {
        multiple_seed_acp_dist(generic_inputs, tmva_info);
        // Apply Sweights to pdf fit to real data
    }
    else if (operation_option == 8)
    {
        // For this make sure the split data files do not include a pidk
        // selection
        plot_sweighted_distributions(generic_inputs, tmva_info);
    }
    else if (operation_option == 9)
    {
        split_by_year_and_polarity(generic_inputs, tmva_info);
    }
    else if (operation_option == 10)
    {
        split_snapshotted_data_into_fifths(generic_inputs, tmva_info);
    }
    else if (operation_option == 11)
    {
        choose_optimal_selection(generic_inputs, tmva_info);
    }
    else if ((operation_option == 12 || operation_option == 13) && data_collection_option == 3)
    {
        std::cout << "Be aware that data collection option is set to 3 in "
                     "the config file, which "
                     "means calculations will be performed for all raw data and "
                     "MC files, which does not make sense for cross check and split "
                     "measurement functionality. Exiting...\n";
        exit(0);
        // Be aware of data collection option in config for anything involving
        // simultaneous fit. Needs to be set to something that makes sense for
        // operation option. E.g, kinematic cross check (cross_check == true)
        // needs to have data_operation_option == 1. See general_config.txt
        // for explanation
    }
    else if (operation_option == 12)
    {
        araw_minus_adet(generic_inputs, tmva_info);
    }
    else if (operation_option == 13)
    {
        compute_detector_asymmetry(generic_inputs, tmva_info);
    }
    else if (operation_option == 14)
    {
        make_raw_mass_dist_plots(generic_inputs, tmva_info);
    }
    else if (operation_option == 15)
    {
        count_lzero_hadron_tos_passes(generic_inputs, tmva_info);
    }
    else if (operation_option == 16)
    {
        background_studies(generic_inputs, tmva_info);
    }
    else if (operation_option == 17)
    {
        collect_subjobs_and_snapshot(generic_inputs, tmva_info);
    }
    else if (operation_option == 18)
    {
        collate_split_data(generic_inputs, tmva_info);
    }
    else if (operation_option == 19)
    {
        refilter_and_process_split_data(generic_inputs, tmva_info);
    }
    else if (operation_option == 20)
    {
        generate_seeded_files(generic_inputs, tmva_info);
    }
    else if (operation_option == 21)
    {
        multiple_seed_akpi_dist(generic_inputs, tmva_info);
    }
    else if (operation_option == 22)
    {
        multiple_seed_apid_dist(generic_inputs, tmva_info);
    }
    else if (operation_option == 23)
    {
        fit_mc_obtain_mean_and_covariance_matrix(generic_inputs, tmva_info);
    }
    else if (operation_option == 24)
    {
        blinded_acp_cross_checks(generic_inputs, tmva_info);
    }
    else if (operation_option == 25)
    {
        mc_vs_background_training_variables(generic_inputs, tmva_info, signal_cut, background_cut);
    }
    else if (operation_option == 26)
    {
        background_rejection_vs_signal_efficiency(generic_inputs, tmva_info, signal_cut, background_cut);
    }
    else if (operation_option == 27)
    {
        global_tis_asymmetry(generic_inputs, tmva_info);
    }
    else if (operation_option == 28)
    {
        refilter_with_indiv_pidk_req_and_process_split_data(generic_inputs, tmva_info);
    }
    else if (operation_option == 29)
    {
        multiple_seed_indiv_track_pid_requirements_dist(generic_inputs, tmva_info);
    }
    else if (operation_option == 30)
    {
        fit_data_obtain_hilldini_mean_covariance_matrix(generic_inputs, tmva_info);
    }
    else if (operation_option == 31)
    {
        multiple_mc_weighting_apid_akpi_dist(generic_inputs, tmva_info);
    }
    else if (operation_option == 32)
    {
        exchanged_track_background(generic_inputs, tmva_info);
    }
    else if (operation_option == 33)
    {
        swapped_track_background(generic_inputs, tmva_info);
    }
    else if (operation_option == 34)
    {
        fit_hilldini_toy(generic_inputs);
    }
    else if (operation_option == 35)
    {
        global_tos_asymmetry(generic_inputs, tmva_info);
    }
    else if (operation_option == 36)
    {
        toy_tis_asymmetry_test(generic_inputs, tmva_info);
    }
}
