#include "resampling_systematics.h"

#include "araw_seed_study.h"
#include "fit_results.h"
#include "kinematic_cross_checks.h"
#include "pid_asymmetry.h"
#include "ShapeProvider.h"
#include "signal_plot_toolkit.h"
#include "simultaneous_objects.h"
#include "split_by_year_and_polarity.h"
#include "tmva_operations.h"

void generate_seeded_files(input_data generic_inputs, tmva_objects tmva_info)
{
    // Generate a new file for each p3_ID_CB{num} > 0
    // for num in 0 -> tmva_info._new_cb_branches for all years and polarities
    // to use for sampling systematic

    // Get magup magdown directories, then make new directory for cb cut
    // directories, then cut on original file and snapshot that to new file.
    // Then write shell script that uses these as input

    std::vector<std::vector<std::string>> data_properties;
    std::vector<std::vector<std::string>> data_combined_properties;
    std::vector<std::vector<std::string>> mc_properties;
    std::vector<std::vector<std::string>> mc_combined_properties;
    collect_split_collated_data(
        generic_inputs,
        tmva_info,
        data_properties,
        data_combined_properties,
        mc_properties,
        mc_combined_properties
    );

    std::string output_dir{generic_inputs._output_rootfile_dir + "split_mc_rd_data/resampled_split_mc_rd_data"};
    std::filesystem::create_directories(output_dir.c_str());
    std::string default_output_dir{generic_inputs._output_rootfile_dir + "split_mc_rd_data/"};

    int number_of_branches = tmva_info._new_cb_branches;
    std::cout << "Resampling each year, polarity split file into " << number_of_branches
              << " new files with ~ half the candidates...\n";


    ROOT::RDataFrame rdf(generic_inputs._decay_tree, generic_inputs._mc_ntuple_paths[0].c_str());

    std::vector<std::string> columns_to_snapshot = rdf.GetColumnNames();
    std::vector<std::string> temp_columns;
    for (std::string column : columns_to_snapshot)
    {
        if (column.find("p3_ID_CB") == std::string::npos)
        {
            temp_columns.push_back(column);
        }
    }
    columns_to_snapshot = temp_columns;

    for (std::string file : generic_inputs._mc_ntuple_paths)
    {
        std::cout << "Resampling " << file << "...\n";
        ROOT::RDataFrame split_rdf(generic_inputs._decay_tree, file.c_str());
        for (int j{0}; j < number_of_branches; j++)
        {
            std::string resample_branch = "p3_ID_CB" + std::to_string(j + 1);

            std::string resampled_file = file.substr(0, default_output_dir.size())
                                         + "resampled_split_mc_rd_data/"
                                         + file.substr(
                                             default_output_dir.size(),
                                             file.size() - default_output_dir.size()
                                         );

            resampled_file.erase(resampled_file.size() - 5, resampled_file.size() - 1);
            resampled_file += ("_" + resample_branch + ".root");

            std::cout << "Snapshotting " << resampled_file << "...\n";

            split_rdf.Filter(resample_branch + " > 0")
                .Snapshot(generic_inputs._decay_tree, resampled_file.c_str(), columns_to_snapshot);
        }
        std::cout << "Done resampling " << file << "\n";
    }
}

void generate_seeded_files_indiv_track(
    input_data generic_inputs,
    tmva_objects tmva_info,
    ROOT::RDF::RNode& rnode,
    std::string path
)
{
    // Generate a new file for each p3_ID_CB{num} > 0
    // for num in 0 -> tmva_info._new_cb_branches for all years and polarities
    // to use for sampling systematic, for files with individual track
    // requirements. Make sure when generating the preselected split files,
    // the pidk requirement is turned off, then use
    // refilter_with_indiv_pidk_req_and_process_split_data(...)

    // Get magup magdown directories, then make new directory for cb cut
    // directories, then cut on original file and snapshot that to new file.
    // Then write shell script that uses these as input

    std::string output_dir{generic_inputs._output_rootfile_dir + "split_mc_rd_data/resampled_split_mc_rd_data"};
    std::filesystem::create_directories(output_dir.c_str());
    std::string default_output_dir{generic_inputs._output_rootfile_dir + "split_mc_rd_data/"};

    int number_of_branches = tmva_info._new_cb_branches;
    std::cout << "Resampling each year, polarity split file into " << number_of_branches
              << " new files with ~ half the candidates...\n";

    std::vector<std::string> columns_to_snapshot = rnode.GetColumnNames();
    std::vector<std::string> temp_columns;
    for (std::string column : columns_to_snapshot)
    {
        if (column.find("p3_ID_CB") == std::string::npos)
        {
            temp_columns.push_back(column);
        }
    }
    columns_to_snapshot = temp_columns;

    for (int j{0}; j < number_of_branches; j++)
    {
        std::string resample_branch = "p3_ID_CB" + std::to_string(j + 1);

        std::string resampled_file = path.substr(0, default_output_dir.size()) + "resampled_split_mc_rd_data/"
                                     + path.substr(
                                         default_output_dir.size(),
                                         path.size() - default_output_dir.size()
                                     );

        resampled_file.erase(resampled_file.size() - 5, resampled_file.size() - 1);
        resampled_file += ("_" + resample_branch + ".root");

        std::cout << "Snapshotting " << resampled_file << "...\n";

        rnode.Filter(resample_branch + " > 0")
            .Snapshot(generic_inputs._decay_tree, resampled_file.c_str(), columns_to_snapshot);
    }
    std::cout << "Done resampling " << path << "\n";
}

void multiple_seed_akpi_dist(input_data generic_inputs, tmva_objects tmva_info)
{
    int number_of_branches = tmva_info._new_cb_branches;

    std::vector<std::vector<std::string>> properties, combined_properties;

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

    // Single measurements (no combination)
    properties = mc_properties;
    combined_properties = mc_properties;

    std::vector<double> total_kpi_asymmetries(number_of_branches);
    std::vector<double> total_kpi_asymmetry_errs(number_of_branches);

    // Making sure the gbr outputs are used
    generic_inputs._gbr_kpi_asym = true;

    int num_missing_values{0};
    if (number_of_branches > 1)
    {
        // Make sure number_of_branches is the number of samplings you
        // want
        // Also need to do split_by_year_and_polarity with this
        // number_of_branches set to this value, to generate the various
        // random 50/50 split branches for each polarity, year
        std::vector<int> unique_seeds(number_of_branches);
        std::iota(std::begin(unique_seeds), std::end(unique_seeds), 1);

        for (unsigned i{0}; i < unique_seeds.size(); i++)
        {
            std::vector<std::vector<double>> kpi_vals = collect_kpi_asymmetry_vals(
                generic_inputs,
                tmva_info,
                properties,
                combined_properties,
                true,
                num_missing_values,
                true,
                i,
                true
            );

            int num_results = (int) combined_properties.size();

            double total_kpi_asymmetry{0};
            double total_kpi_asymmetry_err{0};

            for (unsigned j{0}; j < combined_properties.size(); j++)
            {
                total_kpi_asymmetry += kpi_vals[0][j];
                total_kpi_asymmetry_err += std::pow(kpi_vals[1][j], 2);
            }

            total_kpi_asymmetry /= num_results;
            total_kpi_asymmetry_err = std::sqrt(total_kpi_asymmetry_err) / (1.0 * num_results);

            total_kpi_asymmetries[i] = total_kpi_asymmetry;
            total_kpi_asymmetry_errs[i] = total_kpi_asymmetry_err;

            std::cout << "\n\nAveraged KPi asymmetry over all splits for "
                         "seed "
                      << i + 1 << ": " << total_kpi_asymmetry << " +/- " << total_kpi_asymmetry_err << "\n\n";
        }
    }
    else
    {
        std::cout << "There is <= one charge ID branches set in the "
                     "config file. Multiple seed AKPi distributions are not possible. "
                     "Exiting...\n";
        exit(0);
    }
    std::cout << "Number of missing values: " << num_missing_values << "\n";

    double_vectors akpi_distributions = {total_kpi_asymmetries, total_kpi_asymmetry_errs};

    std::vector<std::string> varnames = {"A_KPi", "A_KPi Error"};

    std::cout << "\n";
    for (unsigned i{0}; i < akpi_distributions.size(); i++)
    {
        std::tuple<double, double, double> mean_stddev_rms = mean_stddev_rms_calc(akpi_distributions[i]);

        std::cout << varnames[i] << " mean: " << std::get<0>(mean_stddev_rms) << "\n";
        std::cout << varnames[i] << " standard deviation: " << std::get<1>(mean_stddev_rms) << "\n";
        std::cout << varnames[i] << " RMS: " << std::get<2>(mean_stddev_rms) << "\n";

        plot_acp_seed_dist(generic_inputs, akpi_distributions[i], varnames[i]);
    }
}

void multiple_seed_apid_dist(input_data generic_inputs, tmva_objects tmva_info)
{
    int number_of_branches = tmva_info._new_cb_branches;

    std::vector<std::vector<std::string>> properties, combined_properties;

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

    properties = mc_properties;
    combined_properties = mc_properties;

    std::vector<double> total_pid_asymmetries(number_of_branches);
    std::vector<double> total_pid_asymmetry_errs(number_of_branches);

    if (number_of_branches > 1)
    {
        // Make sure number_of_branches is the number of samplings you
        // want
        // Also need to do split_by_year_and_polarity with this
        // number_of_branches set to this value, to generate the various
        // random 50/50 split branches for each polarity, year
        std::vector<int> unique_seeds(number_of_branches);
        std::iota(std::begin(unique_seeds), std::end(unique_seeds), 1);

        for (unsigned i{0}; i < unique_seeds.size(); i++)
        {
            std::vector<std::vector<double>> pid_vals = collect_pid_asymmetry_vals(
                generic_inputs,
                tmva_info,
                properties,
                combined_properties,
                true,
                i,
                true
            );

            int num_results = (int) combined_properties.size();

            double total_pid_asymmetry{0};
            double total_pid_asymmetry_err{0};

            for (unsigned j{0}; j < combined_properties.size(); j++)
            {
                total_pid_asymmetry += pid_vals[0][j];
                total_pid_asymmetry_err += std::pow(pid_vals[1][j], 2);
            }

            total_pid_asymmetry /= num_results;
            total_pid_asymmetry_err = std::sqrt(total_pid_asymmetry_err) / (1.0 * num_results);

            total_pid_asymmetries[i] = total_pid_asymmetry;
            total_pid_asymmetry_errs[i] = total_pid_asymmetry_err;

            std::cout << "\n\nAveraged PID asymmetry over all splits for seed " << i + 1 << ": "
                      << total_pid_asymmetry << " +/- " << total_pid_asymmetry_err << "\n\n";
        }
    }
    else
    {
        std::cout << "There is <= one charge ID branches set in the "
                     "config file. Multiple seed PID distributions are not possible. "
                     "Exiting...\n";
    }

    double_vectors pid_distributions = {total_pid_asymmetries, total_pid_asymmetry_errs};

    std::vector<std::string> varnames = {"A_PID", "A_PID Error"};

    std::cout << "\n";
    for (unsigned i{0}; i < pid_distributions.size(); i++)
    {
        std::tuple<double, double, double> mean_stddev_rms = mean_stddev_rms_calc(pid_distributions[i]);

        std::cout << varnames[i] << " mean: " << std::get<0>(mean_stddev_rms) << "\n";
        std::cout << varnames[i] << " standard deviation: " << std::get<1>(mean_stddev_rms) << "\n";
        std::cout << varnames[i] << " RMS: " << std::get<2>(mean_stddev_rms) << "\n";

        plot_acp_seed_dist(generic_inputs, pid_distributions[i], varnames[i]);
    }
}

void multiple_seed_indiv_track_pid_requirements_dist(input_data generic_inputs, tmva_objects tmva_info)
{
    int number_of_branches = tmva_info._new_cb_branches;

    std::vector<std::vector<std::string>> properties, combined_properties;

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

    properties = mc_properties;
    combined_properties = mc_properties;

    std::vector<double> total_indiv_pid_asymmetries(number_of_branches);
    std::vector<double> total_indiv_pid_asymmetry_errs(number_of_branches);
    std::vector<double> total_pid_asymmetries(number_of_branches);
    std::vector<double> total_pid_asymmetry_errs(number_of_branches);
    std::vector<double> total_pid_differences(number_of_branches);
    std::vector<double> total_pid_difference_errs(number_of_branches);

    if (number_of_branches > 1)
    {
        // Make sure number_of_branches is the number of samplings you
        // want
        // Also need to do split_by_year_and_polarity with this
        // number_of_branches set to this value, to generate the various
        // random 50/50 split branches for each polarity, year
        std::vector<int> unique_seeds(number_of_branches);
        std::iota(std::begin(unique_seeds), std::end(unique_seeds), 1);

        for (unsigned i{0}; i < unique_seeds.size(); i++)
        {
            std::vector<std::vector<double>> pid_vals = collect_pid_asymmetry_vals(
                generic_inputs,
                tmva_info,
                properties,
                combined_properties,
                true,
                i,
                true
            );

            int num_results = (int) combined_properties.size();

            double total_pid_asymmetry{0};
            double total_pid_asymmetry_err{0};

            for (unsigned j{0}; j < combined_properties.size(); j++)
            {
                total_pid_asymmetry += pid_vals[0][j];
                total_pid_asymmetry_err += std::pow(pid_vals[1][j], 2);
            }

            total_pid_asymmetry /= (1.0 * num_results);
            total_pid_asymmetry_err = std::sqrt(total_pid_asymmetry_err) / (1.0 * num_results);

            total_pid_asymmetries[i] = total_pid_asymmetry;
            total_pid_asymmetry_errs[i] = total_pid_asymmetry_err;

            std::cout << "\n\nAveraged PID asymmetry over all splits for seed " << i + 1
                      << " and no indiv track req: " << total_pid_asymmetry << " +/- "
                      << total_pid_asymmetry_err << "\n\n";

            double total_indiv_pid_asymmetry{0};
            double total_indiv_pid_asymmetry_err{0};
            for (unsigned j{0}; j < generic_inputs._pidgen_tracks.size(); j++)
            {
                std::vector<std::vector<double>> pid_vals = collect_pid_asymmetry_vals(
                    generic_inputs,
                    tmva_info,
                    properties,
                    combined_properties,
                    true,
                    i,
                    true,
                    true,
                    j
                );

                int num_results = (int) combined_properties.size();

                total_pid_asymmetry = 0;
                total_pid_asymmetry_err = 0;

                for (unsigned k{0}; k < combined_properties.size(); k++)
                {
                    total_pid_asymmetry += pid_vals[0][k];
                    total_pid_asymmetry_err += std::pow(pid_vals[1][k], 2);
                }

                total_indiv_pid_asymmetry += total_pid_asymmetry / (1.0 * num_results);
                total_indiv_pid_asymmetry_err += std::pow(
                    std::sqrt(total_pid_asymmetry_err) / (1.0 * num_results),
                    2
                );
            }
            total_indiv_pid_asymmetries[i] = total_indiv_pid_asymmetry
                                             / (1.0 * generic_inputs._pidgen_tracks.size());
            total_indiv_pid_asymmetry_errs[i] = std::sqrt(total_pid_asymmetry_err)
                                                / (1.0 * generic_inputs._pidgen_tracks.size());

            std::cout << "\n\nAveraged PID asymmetry over all splits for seed " << i + 1
                      << " and indiv pidk reqs " << total_indiv_pid_asymmetry << " +/- "
                      << total_indiv_pid_asymmetry_err << "\n\n";

            total_pid_differences[i] = total_pid_asymmetries[i] - total_indiv_pid_asymmetries[i];
            total_pid_difference_errs[i] = std::sqrt(
                std::pow(total_pid_asymmetry_errs[i], 2) + std::pow(total_indiv_pid_asymmetry_errs[i], 2)
            );

            std::cout << "\n\nDifference between PID asymmetries: " << total_pid_differences[i] << " +/- "
                      << total_pid_difference_errs[i] << "\n";
        }
    }
    else
    {
        std::cout << "There is <= one charge ID branches set in the "
                     "config file. Multiple seed PID distributions are not possible. "
                     "Exiting...\n";
    }

    double_vectors pid_distributions = {total_pid_differences, total_pid_difference_errs};

    std::vector<std::string> varnames = {"A_PID Difference", "A_PID Difference Error"};

    std::cout << "\n";
    for (unsigned i{0}; i < pid_distributions.size(); i++)
    {
        std::tuple<double, double, double> mean_stddev_rms = mean_stddev_rms_calc(pid_distributions[i]);

        std::cout << varnames[i] << " mean: " << std::get<0>(mean_stddev_rms) << "\n";
        std::cout << varnames[i] << " standard deviation: " << std::get<1>(mean_stddev_rms) << "\n";
        std::cout << varnames[i] << " RMS: " << std::get<2>(mean_stddev_rms) << "\n";

        plot_acp_seed_dist(generic_inputs, pid_distributions[i], varnames[i]);
    }
}

void multiple_mc_weighting_apid_akpi_dist(input_data generic_inputs, tmva_objects tmva_info)
{
    int number_of_branches = tmva_info._new_cb_branches;
    std::vector<std::vector<std::string>> properties, combined_properties;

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

    properties = mc_properties;
    combined_properties = mc_properties;
    int num_missing_values{0};

    std::vector<double> total_kpi_pid_asymmetries(number_of_branches);
    std::vector<double> total_kpi_pid_asymmetry_errs(number_of_branches);

    if (number_of_branches > 1)
    {
        // Make sure number_of_branches is the number of samplings you
        // want
        // Also need to do split_by_year_and_polarity with this
        // number_of_branches set to this value, to generate the various
        // random 50/50 split branches for each polarity, year
        std::vector<int> unique_seeds(number_of_branches);
        std::iota(std::begin(unique_seeds), std::end(unique_seeds), 1);

        for (unsigned i{0}; i < unique_seeds.size(); i++)
        {
            std::string gbr_weighting = "gbr_weight" + std::to_string(i + 1);
            std::vector<std::vector<double>> pid_vals = collect_pid_asymmetry_vals(
                generic_inputs,
                tmva_info,
                properties,
                combined_properties,
                false,
                -1,
                true,
                false,
                -1,
                gbr_weighting
            );

            int num_results = (int) combined_properties.size();

            double total_pid_asymmetry{0};
            double total_pid_asymmetry_err{0};

            for (unsigned j{0}; j < combined_properties.size(); j++)
            {
                total_pid_asymmetry += pid_vals[0][j];
                total_pid_asymmetry_err += std::pow(pid_vals[1][j], 2);
            }

            total_pid_asymmetry /= num_results;
            total_pid_asymmetry_err = std::sqrt(total_pid_asymmetry_err) / (1.0 * num_results);

            std::cout << "\n\nAveraged PID asymmetry over all splits for weighting " << i + 1 << ": "
                      << total_pid_asymmetry << " +/- " << total_pid_asymmetry_err << "\n\n";

            std::vector<std::vector<double>> kpi_vals = collect_kpi_asymmetry_vals(
                generic_inputs,
                tmva_info,
                properties,
                combined_properties,
                true,
                num_missing_values,
                false,
                0,
                true,
                gbr_weighting
            );

            double total_kpi_asymmetry{0};
            double total_kpi_asymmetry_err{0};

            for (unsigned j{0}; j < combined_properties.size(); j++)
            {
                total_kpi_asymmetry += kpi_vals[0][j];
                total_kpi_asymmetry_err += std::pow(kpi_vals[1][j], 2);
            }

            total_kpi_asymmetry /= num_results;
            total_kpi_asymmetry_err = std::sqrt(total_kpi_asymmetry_err) / (1.0 * num_results);

            std::cout << "\n\nAveraged KPi asymmetry over all splits for "
                         "seed "
                      << i + 1 << ": " << total_kpi_asymmetry << " +/- " << total_kpi_asymmetry_err << "\n\n";

            total_kpi_pid_asymmetries[i] = total_kpi_asymmetry + total_pid_asymmetry;
            total_kpi_pid_asymmetry_errs[i] = std::sqrt(
                std::pow(total_kpi_asymmetry, 2) + std::pow(total_pid_asymmetry, 2)
            );
        }
    }
    else
    {
        std::cout << "There is <= one charge ID branches set in the "
                     "config file. Multiple seed PID distributions are not possible. "
                     "Exiting...\n";
    }

    std::cout << "Number of missing values: " << num_missing_values << "\n";

    // This needs to be changed
    double_vectors pid_distributions = {total_kpi_pid_asymmetries, total_kpi_pid_asymmetry_errs};

    std::vector<std::string> varnames = {"A_KPi plus A_PID", "A_KPi plus A_PID Difference Error"};

    std::cout << "\n";
    for (unsigned i{0}; i < pid_distributions.size(); i++)
    {
        std::tuple<double, double, double> mean_stddev_rms = mean_stddev_rms_calc(pid_distributions[i]);

        std::cout << varnames[i] << " mean: " << std::get<0>(mean_stddev_rms) << "\n";
        std::cout << varnames[i] << " standard deviation: " << std::get<1>(mean_stddev_rms) << "\n";
        std::cout << varnames[i] << " RMS: " << std::get<2>(mean_stddev_rms) << "\n";

        plot_acp_seed_dist(generic_inputs, pid_distributions[i], varnames[i]);
    }
}