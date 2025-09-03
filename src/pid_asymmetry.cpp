#include "pid_asymmetry.h"

#include "kinematic_cross_checks.h"
#include "simultaneous_objects.h"
#include "split_by_year_and_polarity.h"

std::vector<std::vector<double>> collect_pid_asymmetry_vals(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::vector<std::string>> properties,
    std::vector<std::vector<std::string>> combined_properties,
    bool resampling,
    int unique_seed,
    bool single_year_polarity,
    bool indiv_pidk_req,
    int indiv_pid_track,
    std::string gbr_weighting
)
{
    int num_polarities = (int) tmva_info._specific_polarities.size();
    int num_years = (int) tmva_info._mc_years.size();

    bool cross_check = generic_inputs._cross_check;

    int num_scales{5};
    int num_variables{2};
    int num_tracks{3};

    std::vector<double> pid_asymmetries(properties.size());
    std::vector<double> pid_asymmetry_errs(properties.size());

    // If not cross checking, group results by pair of years
    int divider = cross_check ? num_polarities * num_years : num_years / 3;

    int num_results = cross_check ? (num_scales * num_tracks * num_variables)
                                  : (num_polarities * num_years / divider);

    divider = (single_year_polarity && !cross_check) ? 1 : divider;
    num_results = (single_year_polarity && !cross_check) ? num_years * num_polarities : num_results;

    /*
    if (mc_or_data_collection && !cross_check) {
      num_results = num_polarities * num_years;
      divider = 1;
    }
    */

    std::vector<double> combined_pid_asymmetries(num_results);
    std::vector<double> combined_pid_asymmetry_sums(num_results);
    std::vector<double> combined_pid_asymmetry_sum_errs(num_results);
    std::vector<double> combined_pid_asymmetry_errs(num_results);

    double averaged_stat_error{0};
    double averaged_stat_error_weight_sum{0};

    std::string pidcalib_output = generic_inputs._pidcalib_output;
    std::string output_dir = generic_inputs._output_rootfile_dir + "split_mc_rd_data/";

    bool missing_files{false};
    std::vector<std::string> all_missing_files;

    // In fb^-1, for weighting correction combinations
    std::map<std::string, double> luminosities = {
        {"2011", 1.0},
        {"2012", 2.0},
        {"2015", 0.3},
        {"2016", 1.6},
        {"2017", 1.7},
        {"2018", 2.1},
        {"2011, 2012", 3.0},
        {"2015, 2016", 1.9},
        {"2017, 2018", 3.8}
    };
    double luminosity_errors{0.04};

    for (unsigned i{0}; i < properties.size(); i++)
    {
        std::vector<std::string> property = properties[i];
        std::string first_output_file, second_output_file;
        std::string split_file{""};

        if (cross_check)
        {
            split_file = output_dir + "B2DD_" + property[1] + "_MC_" + property[0] + "_OutputFile_"
                         + property[2] + "_" + property[3] + "_FOR_" + property[4] + ".root";

            first_output_file = pidcalib_output + property[0] + "_"
                                + boost::algorithm::to_lower_copy(property[1]) + "_" + property[2] + "_"
                                + property[3] + "_FOR_" + property[4]
                                + "_pidcalib_output_new/pidcalib_efficiencies.root";
            second_output_file = pidcalib_output + property[0] + "_"
                                 + boost::algorithm::to_lower_copy(property[1]) + "_" + property[2] + "_"
                                 + property[3] + "_FOR_" + property[4]
                                 + "_pidcalib_output_abs_new/pidcalib_efficiencies.root";
            std::cout << "Retrieving result for " << property[0] << ", " << property[1] << ", " << property[2]
                      << ", " << property[3] << " for " << property[4] << "\n";
        }
        else
        {
            std::string indiv_req_string = (resampling && indiv_pidk_req)
                                               ? ("_" + generic_inputs._pidgen_tracks[indiv_pid_track] + "_req")
                                               : "";
            std::string resampling_string = resampling ? "_p3_ID_CB" + std::to_string(unique_seed + 1) : "";
            std::string extra_dir = resampling ? "resampled_split_mc_rd_data/" : "";
            split_file = output_dir + extra_dir + "B2DD_" + property[1] + "_MC_" + property[0] + "_OutputFile"
                         + indiv_req_string + resampling_string + ".root";

            first_output_file = pidcalib_output + property[0] + "_"
                                + boost::algorithm::to_lower_copy(property[1]) + indiv_req_string
                                + resampling_string + "_pidcalib_output_new/pidcalib_efficiencies.root";
            second_output_file = pidcalib_output + property[0] + "_"
                                 + boost::algorithm::to_lower_copy(property[1]) + indiv_req_string
                                 + resampling_string + "_pidcalib_output_abs_new/pidcalib_efficiencies.root";
            std::cout << "Retrieving result for " << property[0] << ", " << property[1] << "\n";
        }

        if (gSystem->AccessPathName(first_output_file.c_str()))
        {
            std::cout << "File " << first_output_file << " cannot be found.\n";
            missing_files = true;
            all_missing_files.push_back(first_output_file);
        }
        else if (gSystem->AccessPathName(second_output_file.c_str()))
        {
            std::cout << "File " << second_output_file << " cannot be found.\n";
            all_missing_files.push_back(second_output_file);
            missing_files = true;
        }
        else if (gSystem->AccessPathName(split_file.c_str()))
        {
            std::cout << "File " << split_file << " cannot be found.\n";
            all_missing_files.push_back(split_file);
            missing_files = true;
        }

        std::cout << "Missing files have " << (missing_files ? "" : "not") << " been found.\n";
        if (missing_files)
        {
            continue;
        }

        std::cout << "Charge branch file: " << split_file << "\n";

        ROOT::RDataFrame split_data(generic_inputs._decay_tree, split_file.c_str());

        std::cout << "First and second output files:\n"
                  << first_output_file << "\n"
                  << second_output_file << "\n";

        ROOT::RDataFrame first_pidcalib_rdf("PIDCalibTree", first_output_file.c_str());
        ROOT::RDataFrame second_pidcalib_rdf("PIDCalibTree", second_output_file.c_str());

        std::vector<double> first_pidcalib_stat_errors = *(first_pidcalib_rdf.Take<double>("PIDCalibErr"));
        std::vector<double> second_pidcalib_stat_errors = *(second_pidcalib_rdf.Take<double>("PIDCalibErr"));

        int efficiency_count{(int) generic_inputs._pidgen_tracks.size()};
        if (indiv_pidk_req)
        {
            std::cout << "Individual (" << indiv_pid_track << "th) track PID asymmetry measurement\n";
            efficiency_count = 1;
        }

        std::vector<std::vector<double>> first_track_efficiencies(efficiency_count);
        std::vector<std::vector<double>> second_track_efficiencies(efficiency_count);

        for (int j{0}; j < efficiency_count; j++)
        {
            int branch_index = indiv_pidk_req ? indiv_pid_track : j;
            std::string branchname = generic_inputs._pidgen_tracks[branch_index] + "_PIDCalibEff";
            std::cout << "Reading " << branchname << "...\n";
            first_track_efficiencies[j] = *(first_pidcalib_rdf.Take<double>(branchname.c_str()));
            second_track_efficiencies[j] = *(second_pidcalib_rdf.Take<double>(branchname.c_str()));
        }

        std::vector<double> first_pidcalib_efficiencies(first_track_efficiencies[0].size(), 0);
        std::vector<double> second_pidcalib_efficiencies(second_track_efficiencies[0].size(), 0);

        int split_count = *(split_data.Count());
        int first_pidcalib_count = *(first_pidcalib_rdf.Count());

        for (unsigned j{0}; j < first_pidcalib_efficiencies.size(); j++)
        {
            first_pidcalib_efficiencies[j] = 1.0;
            second_pidcalib_efficiencies[j] = 1.0;

            for (int k{0}; k < efficiency_count; k++)
            {
                if (first_track_efficiencies[k][j] > 0.0)
                {
                    first_pidcalib_efficiencies[j] *= (first_track_efficiencies[k][j]);

                    // if (k < 5) {
                    //   std::cout << "Current Eff for candidate "
                    //   << k << ": " << first_pidcalib_efficiencies[k]
                    //   << "\n";
                    //   std::cout << "Efficiency for "
                    //   << generic_inputs._pidgen_tracks[l]
                    //   << ": " << first_track_efficiencies[l][k] << "\n";
                    // }
                }

                if (second_track_efficiencies[k][j] > 0.0)
                {
                    second_pidcalib_efficiencies[j] *= (second_track_efficiencies[k][j]);
                }
            }
        }


        if (split_count != first_pidcalib_count)
        {
            std::cout << "MC file used for charge split of PID efficiencies "
                         "has unequal event count ("
                      << split_count << " vs. " << first_pidcalib_count
                      << ") to PIDCalib efficiencies file. "
                         "Need to rerun pidcalib.\n";
            exit(0);
        }
        else
        {
            std::cout << "Charge branch and PID efficiency files have equal numbers"
                         " of candidates.\n";
        }


        std::vector<int> charges = *(split_data.Take<int>((tmva_info._real_charge_branch).c_str()));
        std::vector<double> gbr_weights = *(split_data.Take<double>(gbr_weighting.c_str()));

        std::cout << "Post charge read print\n";

        double first_positive_efficiency_sum{0};
        double second_positive_efficiency_sum{0};
        int positive_count{0};
        int positive_candidate_count_reduction{0};
        double positive_candidate_weight_sum{0};

        double first_negative_efficiency_sum{0};
        double second_negative_efficiency_sum{0};
        int negative_count{0};
        int negative_candidate_count_reduction{0};
        double negative_candidate_weight_sum{0};

        std::vector<double> positive_track_efficiency_average(first_track_efficiencies.size(), 0);
        std::vector<double> negative_track_efficiency_average(first_track_efficiencies.size(), 0);

        std::vector<double> positive_track_weight_sum(first_track_efficiencies.size(), 0);
        std::vector<double> negative_track_weight_sum(first_track_efficiencies.size(), 0);

        std::vector<int> positive_track_count_reduction(first_track_efficiencies.size(), 0);
        std::vector<int> negative_track_count_reduction(first_track_efficiencies.size(), 0);

        double positive_stat_error{0};
        double negative_stat_error{0};

        for (unsigned j{0}; j < charges.size(); j++)
        {
            // if (j < 10) {
            //   std::cout << "first_positive_efficiency_sum, "
            //   "first_negative_efficiency_sum: "
            //   << first_positive_efficiency_sum << ", "
            //   << first_negative_efficiency_sum << "\n";
            // }

            if (charges[j] > 0)
            {
                if (first_pidcalib_efficiencies[j] < 1.0)
                {
                    first_positive_efficiency_sum += gbr_weights[j] * first_pidcalib_efficiencies[j];

                    second_positive_efficiency_sum += gbr_weights[j] * second_pidcalib_efficiencies[j];

                    positive_candidate_weight_sum += gbr_weights[j];
                }
                else
                {
                    positive_candidate_count_reduction++;
                }

                for (unsigned k{0}; k < first_track_efficiencies.size(); k++)
                {
                    if (first_track_efficiencies[k][j] > 0.0)
                    {
                        positive_track_efficiency_average[k] += gbr_weights[j] * first_track_efficiencies[k][j];
                        positive_track_weight_sum[k] += gbr_weights[j];
                    }
                    else
                    {
                        positive_track_count_reduction[k]++;
                    }
                }

                positive_stat_error += std::pow(first_pidcalib_stat_errors[j] / 100.0, 2);
                positive_count++;
            }
            else
            {
                if (first_pidcalib_efficiencies[j] < 1.0)
                {
                    first_negative_efficiency_sum += gbr_weights[j] * first_pidcalib_efficiencies[j];

                    second_negative_efficiency_sum += gbr_weights[j] * second_pidcalib_efficiencies[j];

                    negative_candidate_weight_sum += gbr_weights[j];
                }
                else
                {
                    negative_candidate_count_reduction++;
                }

                for (unsigned k{0}; k < first_track_efficiencies.size(); k++)
                {
                    if (first_track_efficiencies[k][j] > 0.0)
                    {
                        negative_track_efficiency_average[k] += gbr_weights[j] * first_track_efficiencies[k][j];
                        negative_track_weight_sum[k] += gbr_weights[j];
                    }
                    else
                    {
                        negative_track_count_reduction[k]++;
                    }
                }
                negative_stat_error += std::pow(first_pidcalib_stat_errors[j] / 100.0, 2);
                negative_count++;
            }
        }

        std::cout << "Post efficiency calculation print\n";

        // std::cout << "First/second positive/negative efficiency sum: "
        // << first_positive_efficiency_sum
        // << ", " << second_positive_efficiency_sum
        // << ", " << first_negative_efficiency_sum
        // << ", " << second_negative_efficiency_sum << "\n";

        int final_positive_count = positive_count - positive_candidate_count_reduction;
        int final_negative_count = negative_count - negative_candidate_count_reduction;
        double first_positive_average = first_positive_efficiency_sum / (1.0 * (positive_candidate_weight_sum));
        double second_positive_average = second_positive_efficiency_sum / (1.0 * positive_candidate_weight_sum);

        double first_negative_average = first_negative_efficiency_sum / (1.0 * negative_candidate_weight_sum);
        double second_negative_average = second_negative_efficiency_sum / (1.0 * negative_candidate_weight_sum);

        // std::cout << "final_positive_count, final_negative_count, "
        // "first_positive_efficiency_sum, first_negative_efficiency_sum, "
        // "first_positive_average, first_negative_average: "
        // << final_positive_count << ", " << final_negative_count << ", "
        // << first_positive_efficiency_sum << ", "
        // << first_negative_efficiency_sum << ", "
        // << first_positive_average << ", " << first_negative_average << "\n";

        for (unsigned j{0}; j < positive_track_efficiency_average.size(); j++)
        {
            positive_track_efficiency_average[j] /= (1.0 * positive_track_weight_sum[j]);
            negative_track_efficiency_average[j] /= (1.0 * negative_track_weight_sum[j]);

            int branch_index = indiv_pidk_req ? indiv_pid_track : j;

            std::cout << "Average PID Efficiencies for " << generic_inputs._pidgen_tracks[branch_index]
                      << ":\n";
            std::cout << "Positive: " << positive_track_efficiency_average[j] << "\n";
            std::cout << "Negative: " << negative_track_efficiency_average[j] << "\n";
        }

        positive_stat_error = std::sqrt(positive_stat_error) / (1.0 * final_positive_count);
        negative_stat_error = std::sqrt(negative_stat_error) / (1.0 * final_negative_count);

        // std::cout << "First and second positive and negative averages "
        // "(first_pos, second_pos, first_neg, second_neg): "
        // << first_positive_average << ", "
        // << second_positive_average << ", " << first_negative_average
        // << ", " << second_negative_average << "\n";

        double positive_error = fabs(first_positive_average - second_positive_average);
        double negative_error = fabs(first_negative_average - second_negative_average);

        std::cout << "Default results for " << property[0] << ", " << property[1] << " MC.\n";
        std::cout << "Positive PID Efficiency: " << first_positive_average << " +/- " << positive_error << "\n";
        std::cout << "Negative PID Efficiency: " << first_negative_average << " +/- " << negative_error << "\n";

        std::cout << "\nAlternative binning scheme results for " << property[0] << ", " << property[1]
                  << " MC.\n";
        std::cout << "Positive PID Efficiency: " << second_positive_average << " +/- " << positive_error
                  << "\n";
        std::cout << "Negative PID Efficiency: " << second_negative_average << " +/- " << negative_error
                  << "\n";


        // Corresponds to how we have defined the raw asymmetry
        double pid_asymmetry = (first_negative_average - first_positive_average)
                               / (first_negative_average + first_positive_average);

        double pid_asymmetry_err_factor = std::sqrt(
            (negative_error * negative_error) + (positive_error * positive_error)
        );

        double pid_asymmetry_err = fabs(
            pid_asymmetry
            * std::sqrt(
                std::pow((pid_asymmetry_err_factor / negative_error), 2)
                + std::pow((pid_asymmetry_err_factor / positive_error), 2)
            )
        );

        double pid_asymmetry_stat_err_factor = std::sqrt(
            (negative_stat_error * negative_stat_error) + (positive_stat_error * positive_stat_error)
        );

        // Calculating statistical error from tool
        double positive_negative_stat_error = fabs(
            pid_asymmetry
            * std::sqrt(
                std::pow((pid_asymmetry_stat_err_factor / negative_stat_error), 2)
                + std::pow((pid_asymmetry_stat_err_factor / positive_stat_error), 2)
            )
        );
        // std::sqrt(std::pow(positive_stat_error, 2)
        // + std::pow(negative_stat_error, 2)) / 2.0;

        std::cout << "Positive, negative, average statistical error: " << positive_stat_error << ", "
                  << negative_stat_error << ", " << positive_negative_stat_error << "\n";

        std::cout << "PID Asymmetry: " << pid_asymmetry << " +/- " << pid_asymmetry_err << "\n";

        pid_asymmetries[i] = pid_asymmetry;
        pid_asymmetry_errs[i] = pid_asymmetry_err;

        int combined_result_index = (int) (i / divider);

        if (cross_check)
        {
            combined_pid_asymmetries[combined_result_index] += pid_asymmetries[i];
            combined_pid_asymmetry_errs[combined_result_index] += std::pow(pid_asymmetry_errs[i], 2);

            averaged_stat_error += std::pow(positive_negative_stat_error, 2);
        }
        else
        {
            double product{pid_asymmetries[i] * luminosities[property[0]]};
            double product_uncertainty = product
                                         * std::sqrt(
                                             std::pow(pid_asymmetry_errs[i] / pid_asymmetries[i], 2)
                                             + std::pow(luminosity_errors / luminosities[property[0]], 2)
                                         );

            combined_pid_asymmetries[combined_result_index] += product;
            combined_pid_asymmetry_sums[combined_result_index] += luminosities[property[0]];
            combined_pid_asymmetry_sum_errs[combined_result_index] += std::pow(luminosity_errors, 2);
            combined_pid_asymmetry_errs[combined_result_index] += std::pow(product_uncertainty, 2);

            averaged_stat_error += std::pow(positive_negative_stat_error * luminosities[property[0]], 2);
            averaged_stat_error_weight_sum += luminosities[property[0]];
        }
    }

    if (missing_files)
    {
        std::cout << "Missing files:\n";
        for (unsigned i{0}; i < all_missing_files.size(); i++)
        {
            std::cout << all_missing_files[i] << "\n";
        }
        exit(0);
    }

    for (int i{0}; i < num_results; i++)
    {
        std::vector<std::string> property = combined_properties[i];

        if (cross_check)
        {
            combined_pid_asymmetries[i] = combined_pid_asymmetries[i] / divider;

            combined_pid_asymmetry_errs[i] = std::sqrt(combined_pid_asymmetry_errs[i]);

            std::cout << "Final corresponding combined PID asymmetry for " << property[0] << " "
                      << property[1] << " for " << property[2] << ": ";
        }
        else
        {
            double final_pid_asymmetry = combined_pid_asymmetries[i] / combined_pid_asymmetry_sums[i];
            // Final stage of w_i sum error prop
            combined_pid_asymmetry_sum_errs[i] = std::sqrt(combined_pid_asymmetry_sum_errs[i]);
            // Final stage of  w_i * A(pid)_i sum error prop
            combined_pid_asymmetry_errs[i] = std::sqrt(combined_pid_asymmetry_errs[i]);
            // Final stage of \sum_i w_i * A(pid) / w_i
            combined_pid_asymmetry_errs
                [i] = final_pid_asymmetry
                      * std::sqrt(
                          std::pow(combined_pid_asymmetry_errs[i] / combined_pid_asymmetries[i], 2)
                          + std::pow(combined_pid_asymmetry_sum_errs[i] / combined_pid_asymmetry_sums[i], 2)
                      );
            // Reassigning to final value
            combined_pid_asymmetries[i] = final_pid_asymmetry;
            // -----------------------
            std::cout << "Final corresponding PID combined asymmetry for " << property[0] << ", "
                      << property[1] << ": ";
        }
        std::cout << combined_pid_asymmetries[i] << " +/- " << combined_pid_asymmetry_errs[i] << "\n";
    }

    std::cout << "\n\nAveraged statistical PID error: ";
    if (cross_check)
    {
        std::cout << std::sqrt(averaged_stat_error) / (1.0 * properties.size()) << "\n";
    }
    else
    {
        std::cout << (std::sqrt(averaged_stat_error) / averaged_stat_error_weight_sum) << "\n";
    }

    // Need to return combined values, not these
    return {combined_pid_asymmetries, combined_pid_asymmetry_errs};
}

double round_to_digits(double value, int digits)
{
    if (value == 0.0)  // otherwise it will return 'nan' due to the log10() of zero
    {
        return 0.0;
    }

    double factor = pow(10.0, digits - ceil(log10(fabs(value))));
    return round(value * factor) / factor;
}

void compute_detector_asymmetry(input_data generic_inputs, tmva_objects tmva_info, bool single_year_polarity)
{
    // Collect and kpi and pid asymmetries and compute the total correction

    std::cout
        << (single_year_polarity ? "Single year/polarity combinations "
                                   "only\n"
                                 : "");

    std::string pidcalib_output = generic_inputs._pidcalib_output;
    std::string output_dir = generic_inputs._output_rootfile_dir + "split_mc_rd_data/";

    int num_polarities = (int) tmva_info._specific_polarities.size();
    int num_years = (int) tmva_info._mc_years.size();

    bool cross_check = generic_inputs._cross_check;

    std::vector<std::string> variables = {"PT", "ETA"};
    std::vector<std::string> tracks = {"P1", "P2", "Z1"};
    std::vector<std::string> scales = {"LOW", "LOW_MEDIUM", "MEDIUM", "HIGH_MEDIUM", "HIGH"};

    int num_variables = (int) variables.size();
    int num_tracks = (int) tracks.size();
    int num_scales = (int) scales.size();

    int divisor{1};
    // Make sure no new charge-blinded ID branches are being snapshotted
    tmva_info._new_cb_branches = 1;
    // Make sure non-gbr KPi asym values are used
    // generic_inputs._gbr_kpi_asym = false;

    std::vector<std::vector<std::string>> data_properties, combined_data_properties, mc_properties,
        combined_mc_properties;

    if (cross_check)
    {
        collect_cross_check_data(
            generic_inputs,
            tmva_info,
            data_properties,
            combined_data_properties,
            mc_properties,
            combined_mc_properties
        );
        // All years and polarities for certain kinematic region
        divisor = num_years * num_polarities;
    }
    else
    {
        collect_split_collated_data(
            generic_inputs,
            tmva_info,
            data_properties,
            combined_data_properties,
            mc_properties,
            combined_mc_properties
        );
        // Pairs of years
        divisor = tmva_info._mc_years.size() / 3;
    }

    std::vector<std::string> all_paths = generic_inputs._mc_ntuple_paths;

    // For araw we need the data
    for (unsigned i{0}; i < all_paths.size(); i++)
    {
        boost::replace_all(all_paths[i], "_MC_", "_RD_");
    }

    int num_results = cross_check ? (num_scales * num_tracks * num_variables)
                                  : (num_polarities * (num_years / divisor));

    // Not combining pid results (as should be done for the final
    // measurement, rather only the corrected asymmetry should be combined
    // over years/polarities) if single_year_polarity is true
    divisor = (single_year_polarity && !cross_check) ? 1 : divisor;

    combined_mc_properties = single_year_polarity ? mc_properties : combined_mc_properties;

    std::vector<std::vector<std::string>> properties = mc_properties;
    std::vector<std::vector<std::string>> combined_properties = combined_mc_properties;

    std::vector<double> b0_araws(num_results, 0);
    std::vector<double> b0_araw_errs(num_results, 0);

    std::vector<double> bs_araws(num_results, 0);
    std::vector<double> bs_araw_errs(num_results, 0);

    std::vector<double> b0_acps(num_results, 0);
    std::vector<double> b0_acp_errs(num_results, 0);

    std::vector<double> bs_acps(num_results, 0);
    std::vector<double> bs_acp_errs(num_results, 0);

    std::vector<double> b0_araw_corrections(num_results, 0);
    std::vector<double> b0_araw_correction_errs(num_results, 0);

    std::vector<double> bs_araw_corrections(num_results, 0);
    std::vector<double> bs_araw_correction_errs(num_results, 0);

    std::vector<std::vector<double>> pid_asymmetry_vals = collect_pid_asymmetry_vals(
        generic_inputs,
        tmva_info,
        mc_properties,
        combined_mc_properties,
        false,
        0,
        single_year_polarity
    );

    std::vector<double> pid_asymmetries = pid_asymmetry_vals[0];
    std::vector<double> pid_asymmetry_errs = pid_asymmetry_vals[1];

    std::vector<double> kpi_asymmetries(num_results);
    std::vector<double> kpi_asymmetry_errs(num_results);

    int num_missing_values{0};

    // For non-cross check case when saving and printing combination results

    // In fb^-1
    std::map<std::string, double> luminosities = generic_inputs._luminosities;

    // int temp_num_results = (num_polarities
    // * ((num_years + 1)/2));

    // std::cout << "Temp num results and kpi asym size: " << temp_num_results
    // << ", " << kpi_asymmetries.size() << "\n";

    // std::vector<double> combined_kpi_asymmetries(num_results);
    // std::vector<double> combined_kpi_asymmetry_sums(num_results);
    // std::vector<double> combined_kpi_asymmetry_errs(num_results);

    if (cross_check)
    {
        std::vector<std::vector<double>> kpi_asymmetry_vals = collect_kpi_asymmetry_vals(
            generic_inputs,
            tmva_info,
            properties,
            combined_properties,
            true,
            num_missing_values,
            false,
            0,
            single_year_polarity
        );

        kpi_asymmetries = kpi_asymmetry_vals[0];
        kpi_asymmetry_errs = kpi_asymmetry_vals[1];
    }
    else
    {
        std::cout << "\nFirst KPi pair\n";
        generic_inputs._alternative_kpi = 0;
        std::vector<std::vector<double>> z1_z2_kpi_asymmetry_vals = collect_kpi_asymmetry_vals(
            generic_inputs,
            tmva_info,
            properties,
            combined_properties,
            true,
            num_missing_values,
            false,
            0,
            single_year_polarity
        );

        std::cout << "\nSecond KPi pair\n";
        generic_inputs._alternative_kpi = 1;
        std::vector<std::vector<double>> p1_p3_kpi_asymmetry_vals = collect_kpi_asymmetry_vals(
            generic_inputs,
            tmva_info,
            properties,
            combined_properties,
            true,
            num_missing_values,
            false,
            0,
            single_year_polarity
        );

        std::cout << "\nThird KPi pair\n";
        generic_inputs._alternative_kpi = 2;
        std::vector<std::vector<double>> p2_z3_kpi_asymmetry_vals = collect_kpi_asymmetry_vals(
            generic_inputs,
            tmva_info,
            properties,
            combined_properties,
            true,
            num_missing_values,
            false,
            0,
            single_year_polarity
        );

        // If not cross checking, group results by pair of years
        // int divider{2};
        // if (tmva_info._mc_years.size() < 6 || single_year_polarity) {
        //   std::cout << "\n\nYears no longer grouped in pairs...\n";
        //   temp_num_results = num_polarities * num_years;
        //   divider = 1;
        // }


        for (unsigned i{0}; i < kpi_asymmetries.size(); i++)
        {
            std::vector<std::string> property = combined_properties[i];
            // Added -1.0 term because we have A(K^+ \pi^-) whereas
            // the tool we use is defined as A(K^- \pi^+)
            kpi_asymmetries[i] = z1_z2_kpi_asymmetry_vals[0][i] + p1_p3_kpi_asymmetry_vals[0][i]
                                 - p2_z3_kpi_asymmetry_vals[0][i];

            kpi_asymmetry_errs[i] = std::sqrt(
                std::pow(z1_z2_kpi_asymmetry_vals[1][i], 2) + std::pow(p1_p3_kpi_asymmetry_vals[1][i], 2)
                + std::pow(p2_z3_kpi_asymmetry_vals[1][i], 2)
            );

            std::cout << "Overall Kpi asymmetry for " << property[0] << ", " << property[1] << ": "
                      << kpi_asymmetries[i] << " +/- " << kpi_asymmetry_errs[i] << "\n";

            // combined_kpi_asymmetries[combined_result_index] +=
            // kpi_asymmetries[i] * luminosities[property[0]];
            // combined_kpi_asymmetry_sums[combined_result_index] +=
            // luminosities[property[0]];
            // combined_kpi_asymmetry_errs[combined_result_index] +=
            // std::pow(kpi_asymmetry_errs[i] * luminosities[property[0]], 2);
        }

        // for (int i{0}; i < num_results; i++) {
        //   std::vector<std::string> property = combined_properties[i];
        //   combined_kpi_asymmetries[i] /= combined_kpi_asymmetry_sums[i];
        //   combined_kpi_asymmetry_errs[i] =
        //   std::sqrt(combined_kpi_asymmetry_errs[i])
        //   / combined_kpi_asymmetry_sums[i];
        //   std::cout << "Final corresponding combined asymmetry for "
        //   << property[0] << ", " << property[1] << ":";

        //   std::cout << combined_kpi_asymmetries[i] << " +/- "
        //   << combined_kpi_asymmetry_errs[i] << "\n";
        // }
    }


    double run_one_b0_aprod{0.0035};
    double run_one_b0_aprod_err{0.0076};

    double run_two_b0_aprod{0.0027};
    double run_two_b0_aprod_err{0.0011};

    double run_one_atos{0.0025799};
    double run_one_atos_err{0.00648523};

    double run_two_atos{-0.000155307};
    double run_two_atos_err{0.00226235};

    double run_one_atis{-0.00681732};
    double run_one_atis_err{0.00317731};

    double run_two_atis{0.00328065};
    double run_two_atis_err{0.00283319};

    double total_b0_acp{0};
    double total_b0_acp_err{0};
    double total_bs_acp{0};
    double total_bs_acp_err{0};

    // Total individual corrections
    double total_pid_asymmetry{0};
    double total_pid_asymmetry_err{0};
    double total_kpi_asymmetry{0};
    double total_kpi_asymmetry_err{0};
    double total_b0_aprod{0.00297586206};
    double total_b0_aprod_err{0.00334137931};

    // Obtained from lzero_asymmetry.cpp (operation 27)
    double total_atis{-0.000201409};
    double total_atis_err{0.00215545};

    double total_atos{0.000787866};
    double total_atos_err{0.00268291};

    double run_one_total_pid_asymmetry{0};
    double run_one_total_pid_asymmetry_err{0};
    double run_two_total_pid_asymmetry{0};
    double run_two_total_pid_asymmetry_err{0};

    double run_one_total_kpi_asymmetry{0};
    double run_one_total_kpi_asymmetry_err{0};
    double run_two_total_kpi_asymmetry{0};
    double run_two_total_kpi_asymmetry_err{0};

    // Total B0
    double total_b0_araw{0};
    double total_b0_araw_err{0};

    double run_one_total_b0_acp{0};
    double run_one_total_b0_acp_err{0};

    double run_one_total_b0_araw{0};
    double run_one_total_b0_araw_err{0};

    double run_two_total_b0_acp{0};
    double run_two_total_b0_acp_err{0};

    double run_two_total_b0_araw{0};
    double run_two_total_b0_araw_err{0};

    double magdown_total_b0_acp{0};
    double magdown_total_b0_acp_err{0};

    double magdown_total_b0_araw{0};
    double magdown_total_b0_araw_err{0};

    double magup_total_b0_acp{0};
    double magup_total_b0_acp_err{0};

    double magup_total_b0_araw{0};
    double magup_total_b0_araw_err{0};

    double magdown_run_one_total_b0_araw{0};
    double magdown_run_one_total_b0_araw_err{0};

    double magup_run_one_total_b0_araw{0};
    double magup_run_one_total_b0_araw_err{0};

    double magdown_run_two_total_b0_araw{0};
    double magdown_run_two_total_b0_araw_err{0};

    double magup_run_two_total_b0_araw{0};
    double magup_run_two_total_b0_araw_err{0};

    double magdown_run_one_total_b0_acp{0};
    double magdown_run_one_total_b0_acp_err{0};

    double magup_run_one_total_b0_acp{0};
    double magup_run_one_total_b0_acp_err{0};

    double magdown_run_two_total_b0_acp{0};
    double magdown_run_two_total_b0_acp_err{0};

    double magup_run_two_total_b0_acp{0};
    double magup_run_two_total_b0_acp_err{0};

    // Total Bs
    double total_bs_araw{0};
    double total_bs_araw_err{0};

    double run_one_total_bs_acp{0};
    double run_one_total_bs_acp_err{0};

    double run_one_total_bs_araw{0};
    double run_one_total_bs_araw_err{0};

    double run_two_total_bs_acp{0};
    double run_two_total_bs_acp_err{0};

    double run_two_total_bs_araw{0};
    double run_two_total_bs_araw_err{0};

    double magdown_total_bs_acp{0};
    double magdown_total_bs_acp_err{0};

    double magdown_total_bs_araw{0};
    double magdown_total_bs_araw_err{0};

    double magup_total_bs_acp{0};
    double magup_total_bs_acp_err{0};

    double magup_total_bs_araw{0};
    double magup_total_bs_araw_err{0};

    double magdown_run_one_total_bs_araw{0};
    double magdown_run_one_total_bs_araw_err{0};

    double magup_run_one_total_bs_araw{0};
    double magup_run_one_total_bs_araw_err{0};

    double magdown_run_two_total_bs_araw{0};
    double magdown_run_two_total_bs_araw_err{0};

    double magup_run_two_total_bs_araw{0};
    double magup_run_two_total_bs_araw_err{0};

    double magdown_run_one_total_bs_acp{0};
    double magdown_run_one_total_bs_acp_err{0};

    double magup_run_one_total_bs_acp{0};
    double magup_run_one_total_bs_acp_err{0};

    double magdown_run_two_total_bs_acp{0};
    double magdown_run_two_total_bs_acp_err{0};

    double magup_run_two_total_bs_acp{0};
    double magup_run_two_total_bs_acp_err{0};

    // B0 Correction
    double total_b0_araw_correction{0};
    double total_b0_araw_correction_err{0};
    double total_b0_araw_correction_sum{0};

    double run_one_total_b0_araw_correction{0};
    double run_one_total_b0_araw_correction_err{0};
    double run_one_total_b0_araw_correction_sum{0};

    double run_two_total_b0_araw_correction{0};
    double run_two_total_b0_araw_correction_err{0};
    double run_two_total_b0_araw_correction_sum{0};

    double magdown_total_b0_araw_correction{0};
    double magdown_total_b0_araw_correction_err{0};
    double magdown_total_b0_araw_correction_sum{0};

    double magup_total_b0_araw_correction{0};
    double magup_total_b0_araw_correction_err{0};
    double magup_total_b0_araw_correction_sum{0};

    double magdown_run_one_total_b0_araw_correction{0};
    double magdown_run_one_total_b0_araw_correction_err{0};
    double magdown_run_one_total_b0_araw_correction_sum{0};

    double magup_run_one_total_b0_araw_correction{0};
    double magup_run_one_total_b0_araw_correction_err{0};
    double magup_run_one_total_b0_araw_correction_sum{0};

    double magdown_run_two_total_b0_araw_correction{0};
    double magdown_run_two_total_b0_araw_correction_err{0};
    double magdown_run_two_total_b0_araw_correction_sum{0};

    double magup_run_two_total_b0_araw_correction{0};
    double magup_run_two_total_b0_araw_correction_err{0};
    double magup_run_two_total_b0_araw_correction_sum{0};


    // Bs Correction
    double total_bs_araw_correction{0};
    double total_bs_araw_correction_err{0};
    double total_bs_araw_correction_sum{0};

    double run_one_total_bs_araw_correction{0};
    double run_one_total_bs_araw_correction_err{0};
    double run_one_total_bs_araw_correction_sum{0};

    double run_two_total_bs_araw_correction{0};
    double run_two_total_bs_araw_correction_err{0};
    double run_two_total_bs_araw_correction_sum{0};

    double magdown_total_bs_araw_correction{0};
    double magdown_total_bs_araw_correction_err{0};
    double magdown_total_bs_araw_correction_sum{0};

    double magup_total_bs_araw_correction{0};
    double magup_total_bs_araw_correction_err{0};
    double magup_total_bs_araw_correction_sum{0};

    double magdown_run_one_total_bs_araw_correction{0};
    double magdown_run_one_total_bs_araw_correction_err{0};
    double magdown_run_one_total_bs_araw_correction_sum{0};

    double magup_run_one_total_bs_araw_correction{0};
    double magup_run_one_total_bs_araw_correction_err{0};
    double magup_run_one_total_bs_araw_correction_sum{0};

    double magdown_run_two_total_bs_araw_correction{0};
    double magdown_run_two_total_bs_araw_correction_err{0};
    double magdown_run_two_total_bs_araw_correction_sum{0};

    double magup_run_two_total_bs_araw_correction{0};
    double magup_run_two_total_bs_araw_correction_err{0};
    double magup_run_two_total_bs_araw_correction_sum{0};

    std::vector<std::string> run_one_paths;
    std::vector<std::string> run_two_paths;
    std::vector<std::string> magdown_paths;
    std::vector<std::string> magup_paths;
    std::vector<std::string> magdown_run_one_paths;
    std::vector<std::string> magup_run_one_paths;
    std::vector<std::string> magdown_run_two_paths;
    std::vector<std::string> magup_run_two_paths;

    std::cout << "\n\n\n --------- Performing Weighted Averages --------- "
                 "\n\n\n";

    for (unsigned i{0}; i < combined_properties.size(); i++)
    {
        std::vector<std::string> property = combined_properties[i];

        // Use MC years but the associated real data
        generic_inputs._mc_or_rd = false;
        generic_inputs._data_collection_option = 0;
        // generic_inputs._data_collection_option = cross_check ? 1 : 0;

        if (!generic_inputs._blinded_acp_study)
        {
            std::cout << "No current functionality to do randomised "
                         "charge with MC. Switch blinded_acp_study (actual charge but "
                         "blinded acp value) to true. Exiting...";
            exit(0);
        }

        generic_inputs._rd_ntuple_paths = std::vector<std::string>(divisor, "");

        for (int j{0}; j < divisor; j++)
        {
            generic_inputs._rd_ntuple_paths[j] = all_paths[i * divisor + j];
        }


        simultaneous_objects* sim_objects = new simultaneous_objects(generic_inputs, tmva_info);

        sim_objects->fit_pdfs(generic_inputs);

        b0_araws[i] = sim_objects->get_shared_params()->_acp_b0->getValV();
        b0_araw_errs[i] = sim_objects->get_shared_params()->_acp_b0->getError();

        bs_araws[i] = sim_objects->get_shared_params()->_acp_bs->getValV();
        bs_araw_errs[i] = sim_objects->get_shared_params()->_acp_bs->getError();


        bool run_one = !cross_check
                       && (property[0].compare("2011, 2012") == 0 || property[0].compare("2011") == 0
                           || property[0].compare("2012") == 0);
        bool run_two = !run_one;
        bool magdown = !cross_check && (property[1].compare("MagDown") == 0);
        bool magup = !magdown;

        if (run_one)
        {
	    // A_CP(\bar{B}^0 \to D_s^-D^+)
            b0_acps[i] = b0_araws[i] - kpi_asymmetries[i] - pid_asymmetries[i] - run_one_b0_aprod
                         - run_one_atis - run_one_atos;

            b0_acp_errs[i] = std::sqrt(
                std::pow(b0_araw_errs[i], 2) + std::pow(kpi_asymmetry_errs[i], 2)
		// Not including this as it is already in the systematics
                // + std::pow(pid_asymmetry_errs[i], 2)
		+ std::pow(run_one_b0_aprod_err, 2)
                + std::pow(run_one_atis_err, 2) + std::pow(run_one_atos_err, 2)
            );

            b0_araw_corrections[i] = -1.0 * kpi_asymmetries[i] - pid_asymmetries[i] - run_one_b0_aprod
                                     - run_one_atis - run_one_atos;

            b0_araw_correction_errs[i] = std::sqrt(
                std::pow(kpi_asymmetry_errs[i], 2)
		// + std::pow(pid_asymmetry_errs[i], 2)
                + std::pow(run_one_b0_aprod_err, 2) + std::pow(run_one_atis_err, 2)
                + std::pow(run_one_atos_err, 2)
            );

            bs_araw_corrections[i] = kpi_asymmetries[i] + pid_asymmetries[i] + run_one_atis
                                     + run_one_atos;

            bs_araw_correction_errs[i] = std::sqrt(
                std::pow(kpi_asymmetry_errs[i], 2)
		// + std::pow(pid_asymmetry_errs[i], 2)
                + std::pow(run_one_atis_err, 2) + std::pow(run_one_atos_err, 2)
            );

            // Opposite sign as A_CP(\bar{B}_s \to D_s^+D^-)
            bs_acps[i] = bs_araws[i] + kpi_asymmetries[i] + pid_asymmetries[i] + run_one_atis + run_one_atos;

            bs_acp_errs[i] = std::sqrt(
                std::pow(bs_araw_errs[i], 2) + std::pow(kpi_asymmetry_errs[i], 2)
                // + std::pow(pid_asymmetry_errs[i], 2)
		// + std::pow(run_one_atis_err, 2)
                + std::pow(run_one_atos_err, 2)
            );

            run_one_total_b0_acp += b0_acps[i] / std::pow(b0_acp_errs[i], 2);
            run_one_total_b0_acp_err += 1.0 / std::pow(b0_acp_errs[i], 2);

            run_one_total_bs_acp += bs_acps[i] / std::pow(bs_acp_errs[i], 2);
            run_one_total_bs_acp_err += 1.0 / std::pow(bs_acp_errs[i], 2);

            run_one_total_b0_araw += b0_araws[i] / std::pow(b0_araw_errs[i], 2);
            run_one_total_b0_araw_err += 1.0 / std::pow(b0_araw_errs[i], 2);

            run_one_total_b0_araw_correction += b0_araw_corrections[i] * luminosities[property[0]];
            run_one_total_b0_araw_correction_sum += luminosities[property[0]];
            run_one_total_b0_araw_correction_err += std::pow(
                b0_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            run_one_total_bs_araw += bs_araws[i] / std::pow(bs_araw_errs[i], 2);
            run_one_total_bs_araw_err += 1.0 / std::pow(bs_araw_errs[i], 2);

            run_one_total_bs_araw_correction += bs_araw_corrections[i] * luminosities[property[0]];
            run_one_total_bs_araw_correction_sum += luminosities[property[0]];
            run_one_total_bs_araw_correction_err += std::pow(
                bs_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            total_bs_araw_correction += bs_araw_corrections[i] * luminosities[property[0]];
            total_bs_araw_correction_sum += luminosities[property[0]];
            total_bs_araw_correction_err += std::pow(bs_araw_correction_errs[i] * luminosities[property[0]], 2);

            run_one_total_pid_asymmetry += pid_asymmetries[i] * luminosities[property[0]];
            run_one_total_pid_asymmetry_err += std::pow(pid_asymmetry_errs[i] * luminosities[property[0]], 2);

            run_one_total_kpi_asymmetry += kpi_asymmetries[i] * luminosities[property[0]];
            run_one_total_kpi_asymmetry_err += std::pow(kpi_asymmetry_errs[i] * luminosities[property[0]], 2);

            for (int j{0}; j < divisor; j++)
            {
                run_one_paths.push_back(generic_inputs._rd_ntuple_paths[j]);
            }

            // run_one_total_pid_asymmetry +=
            // pid_asymmetries[i] / std::pow(pid_asymmetry_errs[i], 2);
            // run_one_total_pid_asymmetry_err +=
            // 1.0 / std::pow(pid_asymmetry_errs[i], 2);

            // run_one_total_kpi_asymmetry +=
            // kpi_asymmetries[i] / std::pow(kpi_asymmetry_errs[i], 2);
            // run_one_total_kpi_asymmetry_err +=
            // 1.0 / std::pow(kpi_asymmetry_errs[i], 2);
        }
        else
        {
            b0_acps[i] = b0_araws[i] - kpi_asymmetries[i] - pid_asymmetries[i] - run_two_b0_aprod
                         - run_two_atis - run_two_atos;

            b0_acp_errs[i] = std::sqrt(
                std::pow(b0_araw_errs[i], 2) + std::pow(kpi_asymmetry_errs[i], 2)
                // + std::pow(pid_asymmetry_errs[i], 2)
		// + std::pow(run_two_b0_aprod_err, 2)
                + std::pow(run_two_atis_err, 2) + std::pow(run_two_atos_err, 2)
            );

            b0_araw_corrections[i] = -1.0 * kpi_asymmetries[i] - pid_asymmetries[i] - run_two_b0_aprod
                                     - run_two_atis - run_two_atos;

            b0_araw_correction_errs[i] = std::sqrt(
                std::pow(kpi_asymmetry_errs[i], 2)
		// + std::pow(pid_asymmetry_errs[i], 2)
                + std::pow(run_two_b0_aprod_err, 2) + std::pow(run_two_atis_err, 2)
                + std::pow(run_two_atos_err, 2)
            );

            bs_araw_corrections[i] = kpi_asymmetries[i] + pid_asymmetries[i] + run_two_atis
                                     + run_two_atos;

            bs_araw_correction_errs[i] = std::sqrt(
                std::pow(kpi_asymmetry_errs[i], 2)
		// + std::pow(pid_asymmetry_errs[i], 2)
                + std::pow(run_two_atis_err, 2) + std::pow(run_two_atos_err, 2)
            );

            bs_acps[i] = bs_araws[i] + kpi_asymmetries[i] + pid_asymmetries[i] + run_two_atis + run_two_atos;

            bs_acp_errs[i] = std::sqrt(
                std::pow(bs_araw_errs[i], 2) + std::pow(kpi_asymmetry_errs[i], 2)
                // + std::pow(pid_asymmetry_errs[i], 2)
		// + std::pow(run_two_atis_err, 2)
                + std::pow(run_two_atos_err, 2)
            );

            run_two_total_b0_acp += b0_acps[i] / std::pow(b0_acp_errs[i], 2);
            run_two_total_b0_acp_err += 1.0 / std::pow(b0_acp_errs[i], 2);

            run_two_total_bs_acp += bs_acps[i] / std::pow(bs_acp_errs[i], 2);
            run_two_total_bs_acp_err += 1.0 / std::pow(bs_acp_errs[i], 2);

            run_two_total_b0_araw += b0_araws[i] / std::pow(b0_araw_errs[i], 2);
            run_two_total_b0_araw_err += 1.0 / std::pow(b0_araw_errs[i], 2);

            run_two_total_b0_araw_correction += b0_araw_corrections[i] * luminosities[property[0]];
            run_two_total_b0_araw_correction_sum += luminosities[property[0]];
            run_two_total_b0_araw_correction_err += std::pow(
                b0_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            run_two_total_bs_araw += bs_araws[i] / std::pow(bs_araw_errs[i], 2);
            run_two_total_bs_araw_err += 1.0 / std::pow(bs_araw_errs[i], 2);

            run_two_total_bs_araw_correction += bs_araw_corrections[i] * luminosities[property[0]];
            run_two_total_bs_araw_correction_sum += luminosities[property[0]];
            run_two_total_bs_araw_correction_err += std::pow(
                bs_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            run_two_total_pid_asymmetry += pid_asymmetries[i] * luminosities[property[0]];
            run_two_total_pid_asymmetry_err += std::pow(pid_asymmetry_errs[i] * luminosities[property[0]], 2);

            run_two_total_kpi_asymmetry += kpi_asymmetries[i] * luminosities[property[0]];
            run_two_total_kpi_asymmetry_err += std::pow(kpi_asymmetry_errs[i] * luminosities[property[0]], 2);

            for (int j{0}; j < divisor; j++)
            {
                run_two_paths.push_back(generic_inputs._rd_ntuple_paths[j]);
            }

            // run_two_total_pid_asymmetry +=
            // pid_asymmetries[i] / std::pow(pid_asymmetry_errs[i], 2);
            // run_two_total_pid_asymmetry_err +=
            // 1.0 / std::pow(pid_asymmetry_errs[i], 2);

            // run_two_total_kpi_asymmetry +=
            // kpi_asymmetries[i] / std::pow(kpi_asymmetry_errs[i], 2);
            // run_two_total_kpi_asymmetry_err +=
            // 1.0 / std::pow(kpi_asymmetry_errs[i], 2);
        }

        if (magdown)
        {
            magdown_total_b0_acp += b0_acps[i] / std::pow(b0_acp_errs[i], 2);
            magdown_total_b0_acp_err += 1.0 / std::pow(b0_acp_errs[i], 2);

            magdown_total_bs_acp += bs_acps[i] / std::pow(bs_acp_errs[i], 2);
            magdown_total_bs_acp_err += 1.0 / std::pow(bs_acp_errs[i], 2);

            magdown_total_b0_araw += b0_araws[i] / std::pow(b0_araw_errs[i], 2);
            magdown_total_b0_araw_err += 1.0 / std::pow(b0_araw_errs[i], 2);

            magdown_total_b0_araw_correction += b0_araw_corrections[i] * luminosities[property[0]];
            magdown_total_b0_araw_correction_sum += luminosities[property[0]];
            magdown_total_b0_araw_correction_err += std::pow(
                b0_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            magdown_total_bs_araw += bs_araws[i] / std::pow(bs_araw_errs[i], 2);
            magdown_total_bs_araw_err += 1.0 / std::pow(bs_araw_errs[i], 2);

            magdown_total_bs_araw_correction += bs_araw_corrections[i] * luminosities[property[0]];
            magdown_total_bs_araw_correction_sum += luminosities[property[0]];
            magdown_total_bs_araw_correction_err += std::pow(
                bs_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            for (int j{0}; j < divisor; j++)
            {
                magdown_paths.push_back(generic_inputs._rd_ntuple_paths[j]);
            }
        }
        else
        {
            magup_total_b0_acp += b0_acps[i] / std::pow(b0_acp_errs[i], 2);
            magup_total_b0_acp_err += 1.0 / std::pow(b0_acp_errs[i], 2);

            magup_total_bs_acp += bs_acps[i] / std::pow(bs_acp_errs[i], 2);
            magup_total_bs_acp_err += 1.0 / std::pow(bs_acp_errs[i], 2);

            magup_total_b0_araw += b0_araws[i] / std::pow(b0_araw_errs[i], 2);
            magup_total_b0_araw_err += 1.0 / std::pow(b0_araw_errs[i], 2);

            magup_total_b0_araw_correction += b0_araw_corrections[i] * luminosities[property[0]];
            magup_total_b0_araw_correction_sum += luminosities[property[0]];
            magup_total_b0_araw_correction_err += std::pow(
                b0_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            magup_total_bs_araw += bs_araws[i] / std::pow(bs_araw_errs[i], 2);
            magup_total_bs_araw_err += 1.0 / std::pow(bs_araw_errs[i], 2);

            magup_total_bs_araw_correction += bs_araw_corrections[i] * luminosities[property[0]];
            magup_total_bs_araw_correction_sum += luminosities[property[0]];
            magup_total_bs_araw_correction_err += std::pow(
                bs_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            for (int j{0}; j < divisor; j++)
            {
                magup_paths.push_back(generic_inputs._rd_ntuple_paths[j]);
            }
        }

        if (magdown && run_one)
        {
            magdown_run_one_total_b0_acp += b0_acps[i] / std::pow(b0_acp_errs[i], 2);
            magdown_run_one_total_b0_acp_err += 1.0 / std::pow(b0_acp_errs[i], 2);

            magdown_run_one_total_bs_acp += bs_acps[i] / std::pow(bs_acp_errs[i], 2);
            magdown_run_one_total_bs_acp_err += 1.0 / std::pow(bs_acp_errs[i], 2);

            magdown_run_one_total_b0_araw += b0_araws[i] / std::pow(b0_araw_errs[i], 2);
            magdown_run_one_total_b0_araw_err += 1.0 / std::pow(b0_araw_errs[i], 2);

            magdown_run_one_total_b0_araw_correction += b0_araw_corrections[i] * luminosities[property[0]];
            magdown_run_one_total_b0_araw_correction_sum += luminosities[property[0]];
            magdown_run_one_total_b0_araw_correction_err += std::pow(
                b0_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            magdown_run_one_total_bs_araw += bs_araws[i] / std::pow(bs_araw_errs[i], 2);
            magdown_run_one_total_bs_araw_err += 1.0 / std::pow(bs_araw_errs[i], 2);

            magdown_run_one_total_bs_araw_correction += bs_araw_corrections[i] * luminosities[property[0]];
            magdown_run_one_total_bs_araw_correction_sum += luminosities[property[0]];
            magdown_run_one_total_bs_araw_correction_err += std::pow(
                bs_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            for (int j{0}; j < divisor; j++)
            {
                magdown_run_one_paths.push_back(generic_inputs._rd_ntuple_paths[j]);
            }
        }
        else if (magdown && run_two)
        {
            magdown_run_two_total_b0_acp += b0_acps[i] / std::pow(b0_acp_errs[i], 2);
            magdown_run_two_total_b0_acp_err += 1.0 / std::pow(b0_acp_errs[i], 2);

            magdown_run_two_total_bs_acp += bs_acps[i] / std::pow(bs_acp_errs[i], 2);
            magdown_run_two_total_bs_acp_err += 1.0 / std::pow(bs_acp_errs[i], 2);

            magdown_run_two_total_b0_araw += b0_araws[i] / std::pow(b0_araw_errs[i], 2);
            magdown_run_two_total_b0_araw_err += 1.0 / std::pow(b0_araw_errs[i], 2);

            magdown_run_two_total_b0_araw_correction += b0_araw_corrections[i] * luminosities[property[0]];
            magdown_run_two_total_b0_araw_correction_sum += luminosities[property[0]];
            magdown_run_two_total_b0_araw_correction_err += std::pow(
                b0_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            magdown_run_two_total_bs_araw += bs_araws[i] / std::pow(bs_araw_errs[i], 2);
            magdown_run_two_total_bs_araw_err += 1.0 / std::pow(bs_araw_errs[i], 2);

            magdown_run_two_total_bs_araw_correction += bs_araw_corrections[i] * luminosities[property[0]];
            magdown_run_two_total_bs_araw_correction_sum += luminosities[property[0]];
            magdown_run_two_total_bs_araw_correction_err += std::pow(
                bs_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            for (int j{0}; j < divisor; j++)
            {
                magdown_run_two_paths.push_back(generic_inputs._rd_ntuple_paths[j]);
            }
        }
        else if (magup && run_one)
        {
            magup_run_one_total_b0_acp += b0_acps[i] / std::pow(b0_acp_errs[i], 2);
            magup_run_one_total_b0_acp_err += 1.0 / std::pow(b0_acp_errs[i], 2);

            magup_run_one_total_bs_acp += bs_acps[i] / std::pow(bs_acp_errs[i], 2);
            magup_run_one_total_bs_acp_err += 1.0 / std::pow(bs_acp_errs[i], 2);

            magup_run_one_total_b0_araw += b0_araws[i] / std::pow(b0_araw_errs[i], 2);
            magup_run_one_total_b0_araw_err += 1.0 / std::pow(b0_araw_errs[i], 2);

            magup_run_one_total_b0_araw_correction += b0_araw_corrections[i] * luminosities[property[0]];
            magup_run_one_total_b0_araw_correction_sum += luminosities[property[0]];
            magup_run_one_total_b0_araw_correction_err += std::pow(
                b0_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            magup_run_one_total_bs_araw += bs_araws[i] / std::pow(bs_araw_errs[i], 2);
            magup_run_one_total_bs_araw_err += 1.0 / std::pow(bs_araw_errs[i], 2);

            magup_run_one_total_bs_araw_correction += bs_araw_corrections[i] * luminosities[property[0]];
            magup_run_one_total_bs_araw_correction_sum += luminosities[property[0]];
            magup_run_one_total_bs_araw_correction_err += std::pow(
                bs_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            for (int j{0}; j < divisor; j++)
            {
                magup_run_one_paths.push_back(generic_inputs._rd_ntuple_paths[j]);
            }
        }
        else
        {
            magup_run_two_total_b0_acp += b0_acps[i] / std::pow(b0_acp_errs[i], 2);
            magup_run_two_total_b0_acp_err += 1.0 / std::pow(b0_acp_errs[i], 2);

            magup_run_two_total_bs_acp += bs_acps[i] / std::pow(bs_acp_errs[i], 2);
            magup_run_two_total_bs_acp_err += 1.0 / std::pow(bs_acp_errs[i], 2);

            magup_run_two_total_b0_araw += b0_araws[i] / std::pow(b0_araw_errs[i], 2);
            magup_run_two_total_b0_araw_err += 1.0 / std::pow(b0_araw_errs[i], 2);

            magup_run_two_total_b0_araw_correction += b0_araw_corrections[i] * luminosities[property[0]];
            magup_run_two_total_b0_araw_correction_sum += luminosities[property[0]];
            magup_run_two_total_b0_araw_correction_err += std::pow(
                b0_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            magup_run_two_total_bs_araw += bs_araws[i] / std::pow(bs_araw_errs[i], 2);
            magup_run_two_total_bs_araw_err += 1.0 / std::pow(bs_araw_errs[i], 2);

            magup_run_two_total_bs_araw_correction += bs_araw_corrections[i] * luminosities[property[0]];
            magup_run_two_total_bs_araw_correction_sum += luminosities[property[0]];
            magup_run_two_total_bs_araw_correction_err += std::pow(
                bs_araw_correction_errs[i] * luminosities[property[0]],
                2
            );

            for (int j{0}; j < divisor; j++)
            {
                magup_run_two_paths.push_back(generic_inputs._rd_ntuple_paths[j]);
            }
        }
        std::cout << "\n";

        std::string for_string = cross_check ? (property[0] + " " + property[1] + " for " + property[2])
                                             : property[0] + ", " + property[1];

        std::cout << "Individual results for " << for_string << ":\n";
        std::cout << "B0 A_raw: " << b0_araws[i] << " +/- " << b0_araw_errs[i] << "\n";

        std::cout << "Bs A_raw: " << bs_araws[i] << " +/- " << bs_araw_errs[i] << "\n";

        std::cout << "A_PID: " << pid_asymmetries[i] << " +/- " << pid_asymmetry_errs[i] << "\n";

        std::cout << "A_KPi: " << kpi_asymmetries[i] << " +/- " << kpi_asymmetry_errs[i] << "\n";

        total_b0_acp += b0_acps[i] / std::pow(b0_acp_errs[i], 2);
        total_b0_acp_err += 1.0 / std::pow(b0_acp_errs[i], 2);
        total_bs_acp += bs_acps[i] / std::pow(bs_acp_errs[i], 2);
        total_bs_acp_err += 1.0 / std::pow(bs_acp_errs[i], 2);

        total_b0_araw += b0_araws[i] / std::pow(b0_araw_errs[i], 2);
        total_b0_araw_err += 1.0 / std::pow(b0_araw_errs[i], 2);

        total_bs_araw += bs_araws[i] / std::pow(bs_araw_errs[i], 2);
        total_bs_araw_err += 1.0 / std::pow(bs_araw_errs[i], 2);

        total_b0_araw_correction += b0_araw_corrections[i] * luminosities[property[0]];
        total_b0_araw_correction_sum += luminosities[property[0]];
        total_b0_araw_correction_err += std::pow(b0_araw_correction_errs[i] * luminosities[property[0]], 2);

        total_bs_araw_correction += bs_araw_corrections[i] * luminosities[property[0]];
        total_bs_araw_correction_sum += luminosities[property[0]];
        total_bs_araw_correction_err += std::pow(bs_araw_correction_errs[i] * luminosities[property[0]], 2);

        total_pid_asymmetry += pid_asymmetries[i] * luminosities[property[0]];
        total_pid_asymmetry_err += std::pow(pid_asymmetry_errs[i] * luminosities[property[0]], 2);

        total_kpi_asymmetry += kpi_asymmetries[i] * luminosities[property[0]];
        total_kpi_asymmetry_err += std::pow(kpi_asymmetry_errs[i] * luminosities[property[0]], 2);

        for (int j{0}; j < divisor; j++)
        {
            generic_inputs._rd_ntuple_paths[j] = all_paths[i * divisor + j];
        }

        delete sim_objects;
    }

    // A_CP's (split)
    total_b0_acp /= total_b0_acp_err;
    total_b0_acp_err = std::sqrt(1.0 / total_b0_acp_err);
    total_bs_acp /= total_bs_acp_err;
    total_bs_acp_err = std::sqrt(1.0 / total_bs_acp_err);

    run_one_total_b0_acp /= run_one_total_b0_acp_err;
    run_one_total_b0_acp_err = std::sqrt(1.0 / run_one_total_b0_acp_err);
    run_one_total_bs_acp /= run_one_total_bs_acp_err;
    run_one_total_bs_acp_err = std::sqrt(1.0 / run_one_total_bs_acp_err);

    run_two_total_b0_acp /= run_two_total_b0_acp_err;
    run_two_total_b0_acp_err = std::sqrt(1.0 / run_two_total_b0_acp_err);
    run_two_total_bs_acp /= run_two_total_bs_acp_err;
    run_two_total_bs_acp_err = std::sqrt(1.0 / run_two_total_bs_acp_err);

    magdown_total_b0_acp /= magdown_total_b0_acp_err;
    magdown_total_b0_acp_err = std::sqrt(1.0 / magdown_total_b0_acp_err);
    magdown_total_bs_acp /= magdown_total_bs_acp_err;
    magdown_total_bs_acp_err = std::sqrt(1.0 / magdown_total_bs_acp_err);

    magup_total_b0_acp /= magup_total_b0_acp_err;
    magup_total_b0_acp_err = std::sqrt(1.0 / magup_total_b0_acp_err);
    magup_total_bs_acp /= magup_total_bs_acp_err;
    magup_total_bs_acp_err = std::sqrt(1.0 / magup_total_bs_acp_err);

    magdown_run_one_total_b0_acp /= magdown_run_one_total_b0_acp_err;
    magdown_run_one_total_b0_acp_err = std::sqrt(1.0 / magdown_run_one_total_b0_acp_err);
    magdown_run_one_total_bs_acp /= magdown_run_one_total_bs_acp_err;
    magdown_run_one_total_bs_acp_err = std::sqrt(1.0 / magdown_run_one_total_bs_acp_err);

    magdown_run_two_total_b0_acp /= magdown_run_two_total_b0_acp_err;
    magdown_run_two_total_b0_acp_err = std::sqrt(1.0 / magdown_run_two_total_b0_acp_err);
    magdown_run_two_total_bs_acp /= magdown_run_two_total_bs_acp_err;
    magdown_run_two_total_bs_acp_err = std::sqrt(1.0 / magdown_run_two_total_bs_acp_err);

    magup_run_one_total_b0_acp /= magup_run_one_total_b0_acp_err;
    magup_run_one_total_b0_acp_err = std::sqrt(1.0 / magup_run_one_total_b0_acp_err);
    magup_run_one_total_bs_acp /= magup_run_one_total_bs_acp_err;
    magup_run_one_total_bs_acp_err = std::sqrt(1.0 / magup_run_one_total_bs_acp_err);

    magup_run_two_total_b0_acp /= magup_run_two_total_b0_acp_err;
    magup_run_two_total_b0_acp_err = std::sqrt(1.0 / magup_run_two_total_b0_acp_err);
    magup_run_two_total_bs_acp /= magup_run_two_total_bs_acp_err;
    magup_run_two_total_bs_acp_err = std::sqrt(1.0 / magup_run_two_total_bs_acp_err);


    // Total individual corrections (using the total araw correction weighting
    // sums because they are the same)
    total_pid_asymmetry /= total_b0_araw_correction_sum;
    total_pid_asymmetry_err = std::sqrt(total_pid_asymmetry_err) / total_b0_araw_correction_sum;

    total_kpi_asymmetry /= total_b0_araw_correction_sum;
    total_kpi_asymmetry_err = std::sqrt(total_kpi_asymmetry_err) / total_b0_araw_correction_sum;

    run_one_total_pid_asymmetry /= run_one_total_b0_araw_correction_sum;
    run_one_total_pid_asymmetry_err = std::sqrt(run_one_total_pid_asymmetry_err)
                                      / run_one_total_b0_araw_correction_sum;

    run_one_total_kpi_asymmetry /= run_one_total_b0_araw_correction_sum;
    run_one_total_kpi_asymmetry_err = std::sqrt(run_one_total_kpi_asymmetry_err)
                                      / run_one_total_b0_araw_correction_sum;

    run_two_total_pid_asymmetry /= run_two_total_b0_araw_correction_sum;
    run_two_total_pid_asymmetry_err = std::sqrt(run_two_total_pid_asymmetry_err)
                                      / run_two_total_b0_araw_correction_sum;

    run_two_total_kpi_asymmetry /= run_two_total_b0_araw_correction_sum;
    run_two_total_kpi_asymmetry_err = std::sqrt(run_two_total_kpi_asymmetry_err)
                                      / run_two_total_b0_araw_correction_sum;

    // Total A raws (split)

    // Total B0 A raws
    total_b0_araw /= total_b0_araw_err;
    total_b0_araw_err = std::sqrt(1.0 / total_b0_araw_err);

    run_one_total_b0_araw /= run_one_total_b0_araw_err;
    run_one_total_b0_araw_err = std::sqrt(1.0 / run_one_total_b0_araw_err);

    run_two_total_b0_araw /= run_two_total_b0_araw_err;
    run_two_total_b0_araw_err = std::sqrt(1.0 / run_two_total_b0_araw_err);

    magdown_total_b0_araw /= magdown_total_b0_araw_err;
    magdown_total_b0_araw_err = std::sqrt(1.0 / magdown_total_b0_araw_err);

    magup_total_b0_araw /= magup_total_b0_araw_err;
    magup_total_b0_araw_err = std::sqrt(1.0 / magup_total_b0_araw_err);

    magdown_run_one_total_b0_araw /= magdown_run_one_total_b0_araw_err;
    magdown_run_one_total_b0_araw_err = std::sqrt(1.0 / magdown_run_one_total_b0_araw_err);

    magup_run_one_total_b0_araw /= magup_run_one_total_b0_araw_err;
    magup_run_one_total_b0_araw_err = std::sqrt(1.0 / magup_run_one_total_b0_araw_err);

    magdown_run_two_total_b0_araw /= magdown_run_two_total_b0_araw_err;
    magdown_run_two_total_b0_araw_err = std::sqrt(1.0 / magdown_run_two_total_b0_araw_err);

    magup_run_two_total_b0_araw /= magup_run_two_total_b0_araw_err;
    magup_run_two_total_b0_araw_err = std::sqrt(1.0 / magup_run_two_total_b0_araw_err);

    // Total Bs A raws
    total_bs_araw /= total_bs_araw_err;
    total_bs_araw_err = std::sqrt(1.0 / total_bs_araw_err);

    run_one_total_bs_araw /= run_one_total_bs_araw_err;
    run_one_total_bs_araw_err = std::sqrt(1.0 / run_one_total_bs_araw_err);

    run_two_total_bs_araw /= run_two_total_bs_araw_err;
    run_two_total_bs_araw_err = std::sqrt(1.0 / run_two_total_bs_araw_err);

    magdown_total_bs_araw /= magdown_total_bs_araw_err;
    magdown_total_bs_araw_err = std::sqrt(1.0 / magdown_total_bs_araw_err);

    magup_total_bs_araw /= magup_total_bs_araw_err;
    magup_total_bs_araw_err = std::sqrt(1.0 / magup_total_bs_araw_err);

    magdown_run_one_total_bs_araw /= magdown_run_one_total_bs_araw_err;
    magdown_run_one_total_bs_araw_err = std::sqrt(1.0 / magdown_run_one_total_bs_araw_err);

    magup_run_one_total_bs_araw /= magup_run_one_total_bs_araw_err;
    magup_run_one_total_bs_araw_err = std::sqrt(1.0 / magup_run_one_total_bs_araw_err);

    magdown_run_two_total_bs_araw /= magdown_run_two_total_bs_araw_err;
    magdown_run_two_total_bs_araw_err = std::sqrt(1.0 / magdown_run_two_total_bs_araw_err);

    magup_run_two_total_bs_araw /= magup_run_two_total_bs_araw_err;
    magup_run_two_total_bs_araw_err = std::sqrt(1.0 / magup_run_two_total_bs_araw_err);

    // Total B0 corrections

    total_b0_araw_correction /= total_b0_araw_correction_sum;
    total_b0_araw_correction_err = std::sqrt(total_b0_araw_correction_err) / total_b0_araw_correction_sum;

    run_one_total_b0_araw_correction /= run_one_total_b0_araw_correction_sum;
    run_one_total_b0_araw_correction_err = std::sqrt(run_one_total_b0_araw_correction_err)
                                           / run_one_total_b0_araw_correction_sum;

    run_two_total_b0_araw_correction /= run_two_total_b0_araw_correction_sum;
    run_two_total_b0_araw_correction_err = std::sqrt(run_two_total_b0_araw_correction_err)
                                           / run_two_total_b0_araw_correction_sum;

    magdown_total_b0_araw_correction /= magdown_total_b0_araw_correction_sum;
    magdown_total_b0_araw_correction_err = std::sqrt(magdown_total_b0_araw_correction_err)
                                           / magdown_total_b0_araw_correction_sum;

    magup_total_b0_araw_correction /= magup_total_b0_araw_correction_sum;
    magup_total_b0_araw_correction_err = std::sqrt(magup_total_b0_araw_correction_err)
                                         / magup_total_b0_araw_correction_sum;

    magdown_run_one_total_b0_araw_correction /= magdown_run_one_total_b0_araw_correction_sum;
    magdown_run_one_total_b0_araw_correction_err = std::sqrt(magdown_total_b0_araw_correction_err)
                                                   / magdown_total_b0_araw_correction_sum;

    magup_run_one_total_b0_araw_correction /= magup_run_one_total_b0_araw_correction_sum;
    magup_run_one_total_b0_araw_correction_err = std::sqrt(magup_total_b0_araw_correction_err)
                                                 / magup_total_b0_araw_correction_sum;

    magdown_run_two_total_b0_araw_correction /= magdown_run_two_total_b0_araw_correction_sum;
    magdown_run_two_total_b0_araw_correction_err = std::sqrt(magdown_total_b0_araw_correction_err)
                                                   / magdown_total_b0_araw_correction_sum;

    magup_run_two_total_b0_araw_correction /= magup_run_two_total_b0_araw_correction_sum;
    magup_run_two_total_b0_araw_correction_err = std::sqrt(magup_total_b0_araw_correction_err)
                                                 / magup_total_b0_araw_correction_sum;

    // Total Bs corrections

    total_bs_araw_correction /= total_bs_araw_correction_sum;
    total_bs_araw_correction_err = std::sqrt(total_bs_araw_correction_err) / total_bs_araw_correction_sum;

    run_one_total_bs_araw_correction /= run_one_total_bs_araw_correction_sum;
    run_one_total_bs_araw_correction_err = std::sqrt(run_one_total_bs_araw_correction_err)
                                           / run_one_total_bs_araw_correction_sum;

    run_two_total_bs_araw_correction /= run_two_total_bs_araw_correction_sum;
    run_two_total_bs_araw_correction_err = std::sqrt(run_two_total_bs_araw_correction_err)
                                           / run_two_total_bs_araw_correction_sum;

    magdown_total_bs_araw_correction /= magdown_total_bs_araw_correction_sum;
    magdown_total_bs_araw_correction_err = std::sqrt(magdown_total_bs_araw_correction_err)
                                           / magdown_total_bs_araw_correction_sum;

    magup_total_bs_araw_correction /= magup_total_bs_araw_correction_sum;
    magup_total_bs_araw_correction_err = std::sqrt(magup_total_bs_araw_correction_err)
                                         / magup_total_bs_araw_correction_sum;

    magdown_run_one_total_bs_araw_correction /= magdown_run_one_total_bs_araw_correction_sum;
    magdown_run_one_total_bs_araw_correction_err = std::sqrt(magdown_total_bs_araw_correction_err)
                                                   / magdown_total_bs_araw_correction_sum;

    magup_run_one_total_bs_araw_correction /= magup_run_one_total_bs_araw_correction_sum;
    magup_run_one_total_bs_araw_correction_err = std::sqrt(magup_total_bs_araw_correction_err)
                                                 / magup_total_bs_araw_correction_sum;

    magdown_run_two_total_bs_araw_correction /= magdown_run_two_total_bs_araw_correction_sum;
    magdown_run_two_total_bs_araw_correction_err = std::sqrt(magdown_total_bs_araw_correction_err)
                                                   / magdown_total_bs_araw_correction_sum;

    magup_run_two_total_bs_araw_correction /= magup_run_two_total_bs_araw_correction_sum;
    magup_run_two_total_bs_araw_correction_err = std::sqrt(magup_total_bs_araw_correction_err)
                                                 / magup_total_bs_araw_correction_sum;

    // Unsplit A_raws all datasets

    double unsplit_b0_araw{0};
    double unsplit_b0_araw_err{0};
    double unsplit_bs_araw{0};
    double unsplit_bs_araw_err{0};

    generic_inputs._rd_ntuple_paths = all_paths;
    generic_inputs._mc_or_rd = false;

    simultaneous_objects* sim_objects = new simultaneous_objects(generic_inputs, tmva_info);

    sim_objects->fit_pdfs(generic_inputs);

    unsplit_b0_araw = sim_objects->get_shared_params()->_acp_b0->getValV();
    unsplit_b0_araw_err = sim_objects->get_shared_params()->_acp_b0->getError();

    unsplit_bs_araw = sim_objects->get_shared_params()->_acp_bs->getValV();
    unsplit_bs_araw_err = sim_objects->get_shared_params()->_acp_bs->getError();

    delete sim_objects;

    if (!cross_check)
    {
        // Unsplit Run I

        double unsplit_run_one_b0_araw{0};
        double unsplit_run_one_b0_araw_err{0};
        double unsplit_run_one_bs_araw{0};
        double unsplit_run_one_bs_araw_err{0};

        generic_inputs._rd_ntuple_paths = run_one_paths;

        sim_objects = new simultaneous_objects(generic_inputs, tmva_info);

        sim_objects->fit_pdfs(generic_inputs);

        unsplit_run_one_b0_araw = sim_objects->get_shared_params()->_acp_b0->getValV();
        unsplit_run_one_b0_araw_err = sim_objects->get_shared_params()->_acp_b0->getError();

        unsplit_run_one_bs_araw = sim_objects->get_shared_params()->_acp_bs->getValV();
        unsplit_run_one_bs_araw_err = sim_objects->get_shared_params()->_acp_bs->getError();

        delete sim_objects;

        // Unsplit Run II

        double unsplit_run_two_b0_araw{0};
        double unsplit_run_two_b0_araw_err{0};
        double unsplit_run_two_bs_araw{0};
        double unsplit_run_two_bs_araw_err{0};

        generic_inputs._rd_ntuple_paths = run_two_paths;

        sim_objects = new simultaneous_objects(generic_inputs, tmva_info);

        sim_objects->fit_pdfs(generic_inputs);

        unsplit_run_two_b0_araw = sim_objects->get_shared_params()->_acp_b0->getValV();
        unsplit_run_two_b0_araw_err = sim_objects->get_shared_params()->_acp_b0->getError();

        unsplit_run_two_bs_araw = sim_objects->get_shared_params()->_acp_bs->getValV();
        unsplit_run_two_bs_araw_err = sim_objects->get_shared_params()->_acp_bs->getError();
        delete sim_objects;

        // Unsplit MagDown

        double unsplit_magdown_b0_araw{0};
        double unsplit_magdown_b0_araw_err{0};
        double unsplit_magdown_bs_araw{0};
        double unsplit_magdown_bs_araw_err{0};

        generic_inputs._rd_ntuple_paths = magdown_paths;

        sim_objects = new simultaneous_objects(generic_inputs, tmva_info);

        sim_objects->fit_pdfs(generic_inputs);

        unsplit_magdown_b0_araw = sim_objects->get_shared_params()->_acp_b0->getValV();
        unsplit_magdown_b0_araw_err = sim_objects->get_shared_params()->_acp_b0->getError();

        unsplit_magdown_bs_araw = sim_objects->get_shared_params()->_acp_bs->getValV();
        unsplit_magdown_bs_araw_err = sim_objects->get_shared_params()->_acp_bs->getError();
        delete sim_objects;

        // Unsplit MagUp

        double unsplit_magup_b0_araw{0};
        double unsplit_magup_b0_araw_err{0};
        double unsplit_magup_bs_araw{0};
        double unsplit_magup_bs_araw_err{0};

        generic_inputs._rd_ntuple_paths = magup_paths;

        sim_objects = new simultaneous_objects(generic_inputs, tmva_info);

        sim_objects->fit_pdfs(generic_inputs);

        unsplit_magup_b0_araw = sim_objects->get_shared_params()->_acp_b0->getValV();
        unsplit_magup_b0_araw_err = sim_objects->get_shared_params()->_acp_b0->getError();

        unsplit_magup_bs_araw = sim_objects->get_shared_params()->_acp_bs->getValV();
        unsplit_magup_bs_araw_err = sim_objects->get_shared_params()->_acp_bs->getError();
        delete sim_objects;

        // Total unsplit A_CP
        // araw + lumi-weighted correction because the latter term is defined
        // as -A_det (- A_P)
        double unsplit_total_b0_acp = unsplit_b0_araw + total_b0_araw_correction;

        double unsplit_total_b0_acp_err = std::sqrt(
            std::pow(unsplit_b0_araw_err, 2) + std::pow(total_b0_araw_correction_err, 2)
        );

        double unsplit_total_bs_acp = unsplit_bs_araw + total_bs_araw_correction;

        double unsplit_total_bs_acp_err = std::sqrt(
            std::pow(unsplit_bs_araw_err, 2) + std::pow(total_bs_araw_correction_err, 2)
        );

        // Run I unsplit A_CP
        double unsplit_run_one_total_b0_acp = unsplit_run_one_b0_araw + run_one_total_b0_araw_correction;
        double unsplit_run_one_total_b0_acp_err = std::sqrt(
            std::pow(unsplit_run_one_b0_araw_err, 2) + std::pow(run_one_total_b0_araw_correction_err, 2)
        );

        double unsplit_run_one_total_bs_acp = unsplit_run_one_bs_araw + run_one_total_bs_araw_correction;
        double unsplit_run_one_total_bs_acp_err = std::sqrt(
            std::pow(unsplit_run_one_bs_araw_err, 2) + std::pow(run_one_total_bs_araw_correction_err, 2)
        );

        // Run II unsplit A_CP
        double unsplit_run_two_total_b0_acp = unsplit_run_two_b0_araw + run_two_total_b0_araw_correction;
        double unsplit_run_two_total_b0_acp_err = std::sqrt(
            std::pow(unsplit_run_two_b0_araw_err, 2) + std::pow(run_two_total_b0_araw_correction_err, 2)
        );

        double unsplit_run_two_total_bs_acp = unsplit_run_two_bs_araw + run_two_total_bs_araw_correction;
        double unsplit_run_two_total_bs_acp_err = std::sqrt(
            std::pow(unsplit_run_two_bs_araw_err, 2) + std::pow(run_two_total_bs_araw_correction_err, 2)
        );

        // MagDown unsplit A_CP
        double unsplit_magdown_total_b0_acp = unsplit_magdown_b0_araw + magdown_total_b0_araw_correction;
        double unsplit_magdown_total_b0_acp_err = std::sqrt(
            std::pow(unsplit_magdown_b0_araw_err, 2) + std::pow(magdown_total_b0_araw_correction_err, 2)
        );

        double unsplit_magdown_total_bs_acp = unsplit_magdown_bs_araw + magdown_total_bs_araw_correction;
        double unsplit_magdown_total_bs_acp_err = std::sqrt(
            std::pow(unsplit_magdown_bs_araw_err, 2) + std::pow(magdown_total_bs_araw_correction_err, 2)
        );

        // MagUp unsplit A_CP
        double unsplit_magup_total_b0_acp = unsplit_magup_b0_araw + magup_total_b0_araw_correction;
        double unsplit_magup_total_b0_acp_err = std::sqrt(
            std::pow(unsplit_magup_b0_araw_err, 2) + std::pow(magup_total_b0_araw_correction_err, 2)
        );

        double unsplit_magup_total_bs_acp = unsplit_magup_bs_araw + magup_total_bs_araw_correction;
        double unsplit_magup_total_bs_acp_err = std::sqrt(
            std::pow(unsplit_magup_bs_araw_err, 2) + std::pow(magup_total_bs_araw_correction_err, 2)
        );


        std::cout << "\n--- THE FOLLOWING VALUES WERE OBTAINED BY FITTING"
                     " AND \n"
                     "CORRECTING A_RAW USING INDIVIDUAL SPLITS/DATASETS AND THEN COMBINING"
                     " TO "
                     "\nFORM A_CP VIA THE ERROR WEIGHTED AVERAGE. THE CORRECTIONS WERE "
                     "LUMINOSITY WEIGHTED. ----\n";

        // B0 total
        std::cout << "\n\n B0 A_CP w/ luminosity-weighted "
                     "correction & stat. error-weighted A_raw over all splits: "
                  << total_b0_acp << " +/- " << total_b0_acp_err << "\n";

        std::cout << "\nThe corresponding B0 A_raw: " << total_b0_araw << " +/- " << total_b0_araw_err << "\n";

        std::cout << "\nThe corresponding B0 A_raw correction: " << total_b0_araw_correction << " +/- "
                  << total_b0_araw_correction_err << "\n";

        std::cout << "\nThe same B0 A_CP over Run I: " << run_one_total_b0_acp << " +/- "
                  << run_one_total_b0_acp_err << "\n";

        std::cout << "\nThe same B0 A_CP over Run II: " << run_two_total_b0_acp << " +/- "
                  << run_two_total_b0_acp_err << "\n";

        std::cout << "\nThe same B0 A_CP for all years at MagDown polarity: " << magdown_total_b0_acp
                  << " +/- " << magdown_total_b0_acp_err << "\n";

        std::cout << "\nThe same B0 A_CP for all years at MagUp polarity: " << magup_total_b0_acp << " +/- "
                  << magup_total_b0_acp_err << "\n";

        std::cout << "\nThe same B0 A_CP over Run I. MagDown: " << magdown_run_one_total_b0_acp << " +/- "
                  << magdown_run_one_total_b0_acp_err << "\n";

        std::cout << "\nThe same B0 A_CP over Run I, MagUp: " << magup_run_one_total_b0_acp << " +/- "
                  << magup_run_one_total_b0_acp_err << "\n";

        std::cout << "\nThe same B0 A_CP over Run II. MagDown: " << magdown_run_two_total_b0_acp << " +/- "
                  << magdown_run_two_total_b0_acp_err << "\n";

        std::cout << "\nThe same B0 A_CP over Run II, MagUp: " << magup_run_two_total_b0_acp << " +/- "
                  << magup_run_two_total_b0_acp_err << "\n";

        double run_one_polarity_b0_acp_diff = fabs(magdown_run_one_total_b0_acp - magup_run_one_total_b0_acp);
        double run_one_polarity_b0_acp_diff_err = std::sqrt(
            std::pow(magdown_run_one_total_b0_acp_err, 2) + std::pow(magup_run_one_total_b0_acp_err, 2)
        );
        double run_one_b0_acp_polarity_sigma = fabs(magdown_run_one_total_b0_acp - magup_run_one_total_b0_acp)
                                               / (std::sqrt(
                                                   std::pow(magdown_run_one_total_b0_acp_err, 2)
                                                   + std::pow(magup_run_one_total_b0_acp_err, 2)
                                               ));

        std::cout << "\nDifference in A_CP(B0) when varying magnet polarity "
                     "for Run I: ";
        std::cout << run_one_polarity_b0_acp_diff << " +/- " << run_one_polarity_b0_acp_diff_err << " (";
        std::cout << run_one_b0_acp_polarity_sigma << " sigma)\n";

        double run_two_polarity_b0_acp_diff = fabs(magdown_run_two_total_b0_acp - magup_run_two_total_b0_acp);
        double run_two_polarity_b0_acp_diff_err = std::sqrt(
            std::pow(magdown_run_two_total_b0_acp_err, 2) + std::pow(magup_run_two_total_b0_acp_err, 2)
        );
        double run_two_b0_acp_polarity_sigma = fabs(magdown_run_two_total_b0_acp - magup_run_two_total_b0_acp)
                                               / (std::sqrt(
                                                   std::pow(magdown_run_two_total_b0_acp_err, 2)
                                                   + std::pow(magup_run_two_total_b0_acp_err, 2)
                                               ));

        std::cout << "\nDifference in A_CP(B0) when varying magnet polarity "
                     "for Run II: ";
        std::cout << run_two_polarity_b0_acp_diff << " +/- " << run_two_polarity_b0_acp_diff_err << " (";
        std::cout << run_two_b0_acp_polarity_sigma << " sigma)\n";

        double total_polarity_b0_acp_diff = fabs(magdown_total_b0_acp - magup_total_b0_acp);
        double total_polarity_b0_acp_diff_err = std::sqrt(
            std::pow(magdown_total_b0_acp_err, 2) + std::pow(magup_total_b0_acp_err, 2)
        );
        double total_b0_acp_polarity_sigma = fabs(magdown_total_b0_acp - magup_total_b0_acp)
                                             / (std::sqrt(
                                                 std::pow(magdown_total_b0_acp_err, 2)
                                                 + std::pow(magup_total_b0_acp_err, 2)
                                             ));

        std::cout << "\nDifference in A_CP(B0) when varying magnet polarity "
                     "for all datasets: ";
        std::cout << total_polarity_b0_acp_diff << " +/- " << total_polarity_b0_acp_diff_err << " (";
        std::cout << total_b0_acp_polarity_sigma << " sigma)\n";

        double b0_run_diff = fabs(run_one_total_b0_acp - run_two_total_b0_acp);
        double b0_run_diff_err = std::sqrt(
            std::pow(run_one_total_b0_acp_err, 2) + std::pow(run_two_total_b0_acp_err, 2)
        );
        double b0_run_sigma = fabs(run_one_total_b0_acp - run_two_total_b0_acp)
                              / std::sqrt(
                                  std::pow(run_one_total_b0_acp_err, 2) + std::pow(run_two_total_b0_acp_err, 2)
                              );

        std::cout << "\nDifference in A_CP(B0) when varying data taking run "
                     "for both polarities: "
                  << b0_run_diff << " +/- " << b0_run_diff_err << "(" << b0_run_sigma << " sigma)\n";

        // Bs total

        std::cout << "\n\n Bs A_CP w/ luminosity-weighted "
                     "correction & stat. error-weighted A_raw over all splits: "
                  << total_bs_acp << " +/- " << total_bs_acp_err << "\n";

        std::cout << "\nThe corresponding Bs A_raw: " << total_bs_araw << " +/- " << total_bs_araw_err << "\n";

        std::cout << "\nThe corresponding Bs A_raw correction: " << total_bs_araw_correction << " +/- "
                  << total_bs_araw_correction_err << "\n";

        std::cout << "\nThe same Bs A_CP over Run I: " << run_one_total_bs_acp << " +/- "
                  << run_one_total_bs_acp_err << "\n";

        std::cout << "\nThe same Bs A_CP over Run II: " << run_two_total_bs_acp << " +/- "
                  << run_two_total_bs_acp_err << "\n";

        std::cout << "\nThe same Bs A_CP for all years at MagDown polarity: " << magdown_total_bs_acp
                  << " +/- " << magdown_total_bs_acp_err << "\n";

        std::cout << "\nThe same Bs A_CP for all years at MagUp polarity: " << magup_total_bs_acp << " +/- "
                  << magup_total_bs_acp_err << "\n";

        std::cout << "\nThe same Bs A_CP over Run I. MagDown: " << magdown_run_one_total_bs_acp << " +/- "
                  << magdown_run_one_total_bs_acp_err << "\n";

        std::cout << "\nThe same Bs A_CP over Run I, MagUp: " << magup_run_one_total_bs_acp << " +/- "
                  << magup_run_one_total_bs_acp_err << "\n";

        std::cout << "\nThe same Bs A_CP over Run II. MagDown: " << magdown_run_two_total_bs_acp << " +/- "
                  << magdown_run_two_total_bs_acp_err << "\n";

        std::cout << "\nThe same Bs A_CP over Run II, MagUp: " << magup_run_two_total_bs_acp << " +/- "
                  << magup_run_two_total_bs_acp_err << "\n";

        double run_one_polarity_bs_acp_diff = fabs(magdown_run_one_total_bs_acp - magup_run_one_total_bs_acp);
        double run_one_polarity_bs_acp_diff_err = std::sqrt(
            std::pow(magdown_run_one_total_bs_acp_err, 2) + std::pow(magup_run_one_total_bs_acp_err, 2)
        );
        double run_one_bs_acp_polarity_sigma = fabs(magdown_run_one_total_bs_acp - magup_run_one_total_bs_acp)
                                               / (std::sqrt(
                                                   std::pow(magdown_run_one_total_bs_acp_err, 2)
                                                   + std::pow(magup_run_one_total_bs_acp_err, 2)
                                               ));

        std::cout << "\nDifference in A_CP(Bs) when varying magnet polarity "
                     "for Run I: ";
        std::cout << run_one_polarity_bs_acp_diff << " +/- " << run_one_polarity_bs_acp_diff_err << " (";
        std::cout << run_one_bs_acp_polarity_sigma << " sigma)\n";

        double run_two_polarity_bs_acp_diff = fabs(magdown_run_two_total_bs_acp - magup_run_two_total_bs_acp);
        double run_two_polarity_bs_acp_diff_err = std::sqrt(
            std::pow(magdown_run_two_total_bs_acp_err, 2) + std::pow(magup_run_two_total_bs_acp_err, 2)
        );
        double run_two_bs_acp_polarity_sigma = fabs(magdown_run_two_total_bs_acp - magup_run_two_total_bs_acp)
                                               / (std::sqrt(
                                                   std::pow(magdown_run_two_total_bs_acp_err, 2)
                                                   + std::pow(magup_run_two_total_bs_acp_err, 2)
                                               ));

        std::cout << "\nDifference in A_CP(Bs) when varying magnet polarity "
                     "for Run II: ";
        std::cout << run_two_polarity_bs_acp_diff << " +/- " << run_two_polarity_bs_acp_diff_err << " (";
        std::cout << run_two_bs_acp_polarity_sigma << " sigma)\n";

        double total_polarity_bs_acp_diff = fabs(magdown_total_bs_acp - magup_total_bs_acp);
        double total_polarity_bs_acp_diff_err = std::sqrt(
            std::pow(magdown_total_bs_acp_err, 2) + std::pow(magup_total_bs_acp_err, 2)
        );
        double total_bs_acp_polarity_sigma = fabs(magdown_total_bs_acp - magup_total_bs_acp)
                                             / (std::sqrt(
                                                 std::pow(magdown_total_bs_acp_err, 2)
                                                 + std::pow(magup_total_bs_acp_err, 2)
                                             ));

        std::cout << "\nDifference in A_CP(Bs) when varying magnet polarity "
                     "for all datasets: ";
        std::cout << total_polarity_bs_acp_diff << " +/- " << total_polarity_bs_acp_diff_err << " (";
        std::cout << total_bs_acp_polarity_sigma << " sigma)\n";

        double bs_run_diff = fabs(run_one_total_bs_acp - run_two_total_bs_acp);
        double bs_run_diff_err = std::sqrt(
            std::pow(run_one_total_bs_acp_err, 2) + std::pow(run_two_total_bs_acp_err, 2)
        );
        double bs_run_sigma = fabs(run_one_total_bs_acp - run_two_total_bs_acp)
                              / std::sqrt(
                                  std::pow(run_one_total_bs_acp_err, 2) + std::pow(run_two_total_bs_acp_err, 2)
                              );

        std::cout << "\nDifference in A_CP(Bs) when varying data taking run "
                     "for both polarities: "
                  << bs_run_diff << " +/- " << bs_run_diff_err << "(" << bs_run_sigma << " sigma)\n";


        // Individual correction totals
        std::cout << "\n\nLuminosity-weighted average for KPi asymmetry "
                     "correction over all splits: "
                  << total_kpi_asymmetry << " +/- " << total_kpi_asymmetry_err << "\n";

        std::cout << "\nLuminosity-weighted average for PID asymmetry "
                     "correction over all splits: "
                  << total_pid_asymmetry << " +/- " << total_pid_asymmetry_err << "\n";

        std::cout << "\nLuminosity-weighted average for KPi asymmetry "
                     "correction over Run I: "
                  << run_one_total_kpi_asymmetry << " +/- " << run_one_total_kpi_asymmetry_err << "\n";

        std::cout << "\nLuminosity-weighted average for PID asymmetry "
                     "correction over Run I: "
                  << run_one_total_pid_asymmetry << " +/- " << run_one_total_pid_asymmetry_err << "\n";

        std::cout << "\nLuminosity-weighted average for KPi asymmetry "
                     "correction over Run II: "
                  << run_two_total_kpi_asymmetry << " +/- " << run_two_total_kpi_asymmetry_err << "\n";

        std::cout << "\nLuminosity-weighted average for PID asymmetry "
                     "correction over Run II: "
                  << run_two_total_pid_asymmetry << " +/- " << run_two_total_pid_asymmetry_err << "\n";

        // B0 total correction
        std::cout << "\nLuminosity-weighted average for correction to "
                     "B0 A_raw over all splits: "
                  << total_b0_araw_correction << " +/- " << total_b0_araw_correction_err << "\n";

        std::cout << "\nThe same correction to B0 A_raw over Run I: " << run_one_total_b0_araw_correction
                  << " +/- " << run_one_total_b0_araw_correction_err << "\n";

        std::cout << "\nThe same correction to B0 A_raw over Run II: " << run_two_total_b0_araw_correction
                  << " +/- " << run_two_total_b0_araw_correction_err << "\n";

        std::cout << "\nThe same correction to B0 A_raw for"
                     " all years at MagDown polarity: "
                  << magdown_total_b0_araw_correction << " +/- " << magdown_total_b0_araw_correction_err
                  << "\n";

        std::cout << "\nThe same correction to B0 A_raw for"
                     " all years at MagUp polarity: "
                  << magup_total_b0_araw_correction << " +/- " << magup_total_b0_araw_correction_err << "\n";

        // Bs total_correction
        std::cout << "\n\nLuminosity-weighted average for correction to "
                     "Bs A_raw over all splits: "
                  << total_bs_araw_correction << " +/- " << total_bs_araw_correction_err << "\n";

        std::cout << "\nThe same correction to Bs A_raw over Run I: " << run_one_total_bs_araw_correction
                  << " +/- " << run_one_total_bs_araw_correction_err << "\n";

        std::cout << "\nThe same correction to Bs A_raw over Run II: " << run_two_total_bs_araw_correction
                  << " +/- " << run_two_total_bs_araw_correction_err << "\n";

        std::cout << "\nThe same correction to Bs A_raw for all years at "
                     "MagDown "
                     "polarity: "
                  << magdown_total_bs_araw_correction << " +/- " << magdown_total_bs_araw_correction_err
                  << "\n";

        std::cout << "\nThe same correction to Bs A_raw for"
                     " all years at MagUp polarity: "
                  << magup_total_bs_araw_correction << " +/- " << magup_total_bs_araw_correction_err << "\n";

        // -------------

        std::cout << "\n\n ----- NOW VALUES OBTAINED BY FITTING A_RAW OVER "
                     "MULTIPLE"
                     " COMBINATIONS OF DATASETS (MORE DATA),\n USING ERROR WEIGHTED "
                     "AVERAGE OF"
                     " ASYMMETRY CORRECTIONS ----- \n\n";

        // ---------- B0 unsplit total --------------
        std::cout << "\nWeighted average for unsplit B0 A_CP over all "
                     "datasets: "
                  << unsplit_total_b0_acp << " +/- " << unsplit_total_b0_acp_err << "\n";

        std::cout << "\nThe corresponding B0 Araw: " << unsplit_b0_araw << " +/- " << unsplit_b0_araw_err
                  << "\n";

        std::cout << "\nThe corresponding correction (same as split "
                     "correction): "
                  << total_b0_araw_correction << " +/- " << total_b0_araw_correction_err << "\n";

        std::cout << "\nThe same unsplit B0 A_CP over Run I: " << unsplit_run_one_total_b0_acp << " +/- "
                  << unsplit_run_one_total_b0_acp_err << "\n";

        std::cout << "\nThe same unsplit B0 A_CP over Run II: " << unsplit_run_two_total_b0_acp << " +/- "
                  << unsplit_run_two_total_b0_acp_err << "\n";

        std::cout << "\nThe same unsplit B0 A_CP for all"
                     " years at MagDown polarity: "
                  << unsplit_magdown_total_b0_acp << " +/- " << unsplit_magdown_total_b0_acp_err << "\n";

        std::cout << "\nThe same unsplit B0 A_CP for all "
                     "years at MagUp polarity: "
                  << unsplit_magup_total_b0_acp << " +/- " << unsplit_magup_total_b0_acp_err << "\n";

        // Bs unsplit total
        std::cout << "\nWeighted average unsplit Bs A_CP over all "
                     "datasets: "
                  << unsplit_total_bs_acp << " +/- " << unsplit_total_bs_acp_err << "\n";

        std::cout << "\nThe corresponding Bs Araw: " << unsplit_bs_araw << " +/- " << unsplit_bs_araw_err
                  << "\n";

        std::cout << "\nThe same unsplit Bs A_CP over Run I: " << unsplit_run_one_total_bs_acp << " +/- "
                  << unsplit_run_one_total_bs_acp_err << "\n";

        std::cout << "\nThe same unsplit Bs A_CP over Run II: " << unsplit_run_two_total_bs_acp << " +/- "
                  << unsplit_run_two_total_bs_acp_err << "\n";

        std::cout << "\nThe same unsplit Bs A_CP for all years at MagDown "
                     "polarity: "
                  << unsplit_magdown_total_bs_acp << " +/- " << unsplit_magdown_total_bs_acp_err << "\n";

        std::cout << "\nThe same unsplit Bs A_CP for all "
                     "years at MagUp polarity: "
                  << unsplit_magup_total_bs_acp << " +/- " << unsplit_magup_total_bs_acp_err << "\n";

        std::cout << "\n\n";

        double total_b0_systematic_err{0.0037};
        double total_bs_systematic_err{0.00974027207};

        // --- Table prints ---
        if (!single_year_polarity)
        {
            std::cout << std::fixed << std::setprecision(4) << "Tables:\n"
                      << "\\begin{table}[h]\n"
                      << "  \\centering\n"
                      << "  \\caption[$A(K\\pi)_{\\text{Total}}$ Measurements]{\n"
                      << "  $A(K\\pi)_{\\text{Total}}$ measurements from "
                         "fits to calibration "
                      << "data "
                      << "reweighted to MC kinematics, categorised by year-pair and "
                      << "magnet "
                      << "polarity. Measurements obtained using MC reweighted to "
                      << "data, "
                      << "for all year and polarity configurations.}\n"
                      << "  \\label{tab::kpiasym}\n"
                      << "  \\begin{tabular}{||c | c | c ||}\n"
                      << "  \\hline\n"
                      << "  Years & Polarity & $K\\pi$ asymmetry  \\\\ \n"
                      << "  [0.5ex]\n"
                      << "  \\hline\n"
                      << "  2011 + 2012 & & $" << kpi_asymmetries[0] << " \\pm " << kpi_asymmetry_errs[0]
                      << "$\\\\ \n"
                      << "  2015 + 2016 & MagDown & $" << kpi_asymmetries[1] << " \\pm "
                      << kpi_asymmetry_errs[1] << "$\\\\ \n"
                      << "  2017 + 2018 & & $" << kpi_asymmetries[2] << " \\pm " << kpi_asymmetry_errs[2]
                      << "$\\\\ \n"
                      << "  \\hline\n"
                      << "  2011 + 2012 & & $" << kpi_asymmetries[3] << " \\pm " << kpi_asymmetry_errs[3]
                      << "$\\\\ \n"
                      << "  2015 + 2016 & MagUp & $" << kpi_asymmetries[4] << " \\pm "
                      << kpi_asymmetry_errs[4] << "$\\\\ \n"
                      << "  2017 + 2018 & & $" << kpi_asymmetries[5] << " \\pm " << kpi_asymmetry_errs[5]
                      << "$\\\\ \n"
                      << "  \\hline\n"
                      << "  \\end{tabular}\n"
                      << "\\end{table}\n\n\n"

                      << "\\begin{table}[h]\n"
                      << "  \\centering\n"
                      << "  \\caption[PID Asymmetry Measurements]{\n"
                      << "  PID asymmetry measurements from the \\texttt{PIDCalib2} tool"
                         " categorised by year-pair and magnet polarity.}\n"
                      << "  \\label{tab::pidasym}\n"
                      << "  \\begin{tabular}{||c | c | c ||}\n"
                      << "  \\hline\n"
                      << "  Years & Polarity & PID asymmetry  \\\\ \n"
                      << "  [0.5ex]\n"
                      << "  \\hline\n"
                      << "  2011 + 2012 & & $" << pid_asymmetries[0] << " \\pm " << pid_asymmetry_errs[0]
                      << "$\\\\ \n"
                      << "  2015 + 2016 & MagDown & $" << pid_asymmetries[1] << " \\pm "
                      << pid_asymmetry_errs[1] << "$\\\\ \n"
                      << "  2017 + 2018 & & $" << pid_asymmetries[2] << " \\pm " << pid_asymmetry_errs[2]
                      << "$\\\\ \n"
                      << "  \\hline\n"
                      << "  2011 + 2012 & & $" << pid_asymmetries[3] << " \\pm " << pid_asymmetry_errs[3]
                      << "$\\\\ \n"
                      << "  2015 + 2016 & MagUp & $" << pid_asymmetries[4] << " \\pm "
                      << pid_asymmetry_errs[4] << "$\\\\ \n"
                      << "  2017 + 2018 & & $" << pid_asymmetries[5] << " \\pm " << pid_asymmetry_errs[5]
                      << "$\\\\ \n"
                      << "  \\hline\n"
                      << "  \\end{tabular}\n"
                      << "\\end{table}\n\n\n"

                      << "\\begin{table}[h]\n"
                      << "  \\centering\n"
                      << "  \\caption[Total Corrections Run I + Run II]{\n"
                      << "  Results for all asymmetry corrections for the both the "
                         "$B^0$ and the $B^0_{\\text{s}}$ for different data taking periods"
                         " and their statistical uncertainties. The result combinations "
                         "are performed using a luminosity-weighted average. The total "
                         "correction is defined as $-A(K\\pi)_{\\text{Total}} - A_{\\text{PID}} "
                         "(-A_{\\text{P}}(B^0)) - A_{\\text{TIS}} - A_{\\text{TOS}}$.}\n"
                      << "  \\label{tab::totrunonecorrections}\n"
                      << "   \\resizebox{1.0\\linewidth}{!}{\\begin{tabular}{|| c | c "
                         "| c | c | c | c | c ||}\n"
                      << "  \\hline\n"
                      << "  Years & $A(K\\pi)_{\\text{Total}}$ & $A_{\\text{PID}}$ & "
                      << "$A_{\\text{P}}(\\bar{B}^0)$ & $A_{\\text{TIS}}$ & $A_{\\text{TOS}}$ & "
                      << "Total ($B^0$, $B^0_{\\text{s}}$) \\\\ \n"
                      << "  [0.5ex]\n"
                      << "  \\hline\n"
                      << "  2011, 2012 & $" << run_one_total_kpi_asymmetry << " \\pm "
                      << run_one_total_kpi_asymmetry_err << "$ & $" << run_one_total_pid_asymmetry << " \\pm "
                      << run_one_total_pid_asymmetry_err << "$ & $" << run_one_b0_aprod << " \\pm "
                      << run_one_b0_aprod_err << "$ & $" << run_one_atis << " \\pm " << run_one_atis_err
                      << "$ & $" << run_one_atos << " \\pm " << run_one_atos_err << "$ & \\makecell{$"
                      << run_one_total_b0_araw_correction << " \\pm " << run_one_total_b0_araw_correction_err
                      << ",$ \\\\"
                      << "$" << run_one_total_bs_araw_correction << " \\pm "
                      << run_one_total_bs_araw_correction_err << "$}\\\\ \n"
                      << "  \\hline\n"
                      << "  2015 - 2018 & $" << run_two_total_kpi_asymmetry << " \\pm "
                      << run_two_total_kpi_asymmetry_err << "$ & $" << run_two_total_pid_asymmetry << " \\pm "
                      << run_two_total_pid_asymmetry_err << "$ & $" << run_two_b0_aprod << " \\pm "
                      << run_two_b0_aprod_err << "$ & $" << run_two_atis << " \\pm " << run_two_atis_err
                      << "$ & $" << run_two_atos << " \\pm " << run_two_atos_err << "$ & \\makecell{$"
                      << run_two_total_b0_araw_correction << " \\pm " << run_two_total_b0_araw_correction_err
                      << ",$ \\\\"
                      << "$" << run_two_total_bs_araw_correction << " \\pm "
                      << run_two_total_bs_araw_correction_err << "$}\\\\ \n"
                      << "  \\hline\n"
                      << "  All years & $" << total_kpi_asymmetry << " \\pm " << total_kpi_asymmetry_err
                      << "$ & $" << total_pid_asymmetry << " \\pm " << total_pid_asymmetry_err << "$ & $"
                      << total_b0_aprod << " \\pm " << total_b0_aprod_err << "$ & $" << total_atis << " \\pm "
                      << total_atis_err << "$ & $" << total_atos << " \\pm " << total_atos_err
                      << "$ & \\makecell{$" << total_b0_araw_correction << " \\pm "
                      << total_b0_araw_correction_err << "$, \\\\"
                      << "$" << total_bs_araw_correction << " \\pm " << total_bs_araw_correction_err
                      << "$}\\\\ \n"
                      << "  \\hline\n"
                      << "  \\end{tabular}}\n"
                      << "\\end{table}\n\n\n"

                      << "\\begin{table}[h]\n"
                      << "  \\centering\n"
                      << "  \\caption[Unblinded CP Asymmetries]{\n"
                      << "  The unblinded CP asymmetries for Run I, Run II and in "
                         "combination. The first uncertainty is statistical and the second "
                         "is systematic.}\n"
                      << "  \\label{tab::unblinded_cp}\n"
                      << "  \\begin{tabular}{||c | c | c | c ||}\n"
                      << "  \\hline\n"
                      << "  Variable & Run I & Run II & Combined \\\\ \n"
                      << "  [0.5ex]\n"
                      << "  \\hline\n"
                      << "  $A_{\\text{CP}}(B^0)$ & $" << run_one_total_b0_acp << " \\pm "
                      << run_one_total_b0_acp_err << " \\pm " << total_b0_systematic_err << "$ & $"
                      << run_two_total_b0_acp << " \\pm " << run_two_total_b0_acp_err << " \\pm "
                      << total_b0_systematic_err << "$ & $" << total_b0_acp << " \\pm " << total_b0_acp_err
                      << " \\pm " << total_b0_systematic_err << "$\\\\ \n"
                      << "  $A_{\\text{CP}}(B^0_{\\text{s}})$ & $" << run_one_total_bs_acp << " \\pm "
                      << run_one_total_bs_acp_err << " \\pm " << total_bs_systematic_err << "$ & $"
                      << run_two_total_bs_acp << " \\pm " << run_two_total_bs_acp_err << " \\pm "
                      << total_bs_systematic_err << "$ & $" << total_bs_acp << " \\pm " << total_bs_acp_err
                      << " \\pm " << total_bs_systematic_err << "$\\\\ \n"
                      << "  \\hline\n"
                      << "  \\end{tabular}\n"
                      << "\\end{table}\n\n\n"

                      << "Table \\ref{tab::unblinded_cp_polarity_comp} will compare "
                      << "$A_{\\text{CP}}$ between magnet polarity, and table "
                      << "\\ref{tab::unblinded_cp_run_comp} will compare $A_{\\text{CP}}$"
                      << " between data taking runs. A difference of $" << total_b0_acp_polarity_sigma
                      << " \\sigma$ is "
                      << "observed statistically for $A_{\\text{CP}}(B^0)$ and $" << total_bs_acp_polarity_sigma
                      << "\\sigma$ statistically for $A_{\\text{CP}}(B_s)$ when comparing"
                      << " magnet polarities. A difference of $" << b0_run_sigma << "\\sigma$ is observed "
                      << "statistically for $A_{\\text{CP}}(B^0)$ and $" << bs_run_sigma << " \\sigma$ "
                      << "statistically for $A_{\\text{CP}}(B^0_{\\text{s}})$  when "
                      << "comparing Run I and Run II. This is deemed (un)acceptable "
                         "since "
                      << "$4$ independent comparisons are performed.\n\n"

                      << "\\begin{table}[h]\n"
                      << "  \\centering\n"
                      << "  \\caption[$A_{\\text{CP}}$ Comparison Between Magnet "
                         "Polarities]{\n"
                      << "  The difference in $A_{\\text{CP}}$ when varying the magnet"
                         " polarity for Run I, Run II, and the combination of Run I and "
                         "II, with the statistical uncertainty.}\n"
                      << "  \\label{tab::unblinded_cp_polarity_comp}\n"
                      << "  \\begin{tabular}{||c | c | c | c ||}\n"
                      << "  \\hline\n"
                      << "  Variable & $\\Delta$ Run I & $\\Delta$ Run II & "
                      << "$\\Delta$ Combined \\\\ \n"
                      << "  [0.5ex]\n"
                      << "  \\hline\n"
                      << "  $A_{\\text{CP}}(B^0)$ & $" << run_one_polarity_b0_acp_diff << " \\pm "
                      << run_one_polarity_b0_acp_diff_err << " \\ (" << run_one_b0_acp_polarity_sigma
                      << "\\sigma)$ & $" << run_two_polarity_b0_acp_diff << " \\pm "
                      << run_two_polarity_b0_acp_diff_err << " \\ (" << run_two_b0_acp_polarity_sigma
                      << "\\sigma)$ & $" << total_polarity_b0_acp_diff << " \\pm "
                      << total_polarity_b0_acp_diff_err << " \\ (" << total_b0_acp_polarity_sigma
                      << "\\sigma)$\\\\ \n"
                      << "  $A_{\\text{CP}}(B^0_{\\text{s}})$ & $" << run_one_polarity_bs_acp_diff << " \\pm "
                      << run_one_polarity_bs_acp_diff_err << " \\ (" << run_one_bs_acp_polarity_sigma
                      << "\\sigma)$ & $" << run_two_polarity_bs_acp_diff << " \\pm "
                      << run_two_polarity_bs_acp_diff_err << " \\ (" << run_two_bs_acp_polarity_sigma
                      << "\\sigma)$ & $" << total_polarity_bs_acp_diff << " \\pm "
                      << total_polarity_bs_acp_diff_err << " \\ (" << total_bs_acp_polarity_sigma
                      << "\\sigma)$\\\\ \n"
                      << "  \\hline\n"
                      << "  \\end{tabular}\n"
                      << "\\end{table}\n\n\n"

                      << "\\begin{table}[h]\n"
                      << "  \\centering\n"
                      << "  \\caption[$A_{\\text{CP}}$ Comparison Between Data Taking "
                         "Runs]{\n"
                      << "  The difference in $A_{\\text{CP}}$ when varying the data "
                         "taking run.}\n"
                      << "  \\label{tab::unblinded_cp_run_comp}\n"
                      << "  \\begin{tabular}{||c | c ||}\n"
                      << "  \\hline\n"
                      << "  Variable & $\\Delta$ \\\\ \n"
                      << "  [0.5ex]\n"
                      << "  \\hline\n"
                      << "  $A_{\\text{CP}}(B^0)$ & $" << b0_run_diff << " \\pm " << b0_run_diff_err
                      << " \\ (" << b0_run_sigma << "\\sigma)$\\\\ \n"
                      << "  $A_{\\text{CP}}(B^0_{\\text{s}})$ & $" << bs_run_diff << " \\pm "
                      << bs_run_diff_err << " \\ (" << bs_run_sigma << "\\sigma)$\\\\ \n"
                      << "  \\hline\n"
                      << "  \\end{tabular}\n"
                      << "\\end{table}\n\n\n";
        }
    }
    // One error-weighted average
    // for each track variable combination for kinematic split,
    // two for polarity split (one per polarity)
    int num_ewas = cross_check ? (num_variables * num_tracks) : num_polarities;

    std::vector<double> b0_araw_ewa_numerators(num_ewas, 0);
    std::vector<double> b0_araw_ewa_denominators(num_ewas, 0);

    std::vector<double> b0_araw_error_weighted_averages(num_ewas, 0);
    std::vector<double> b0_araw_error_weighted_average_errs(num_ewas, 0);

    std::vector<double> bs_araw_ewa_numerators(num_ewas, 0);
    std::vector<double> bs_araw_ewa_denominators(num_ewas, 0);

    std::vector<double> bs_araw_error_weighted_averages(num_ewas, 0);
    std::vector<double> bs_araw_error_weighted_average_errs(num_ewas, 0);

    std::vector<double> b0_correction_numerators(num_ewas, 0);
    std::vector<double> b0_correction_stat_weighted_errors(num_ewas, 0);
    std::vector<double> b0_correction_denominators(num_ewas, 0);

    std::vector<double> b0_correction_lumi_weighted_averages(num_ewas, 0);
    std::vector<double> b0_correction_lumi_weighted_average_errs(num_ewas, 0);

    std::vector<double> bs_correction_numerators(num_ewas, 0);
    std::vector<double> bs_correction_stat_weighted_errors(num_ewas, 0);
    std::vector<double> bs_correction_denominators(num_ewas, 0);

    std::vector<double> bs_correction_lumi_weighted_averages(num_ewas, 0);
    std::vector<double> bs_correction_lumi_weighted_average_errs(num_ewas, 0);

    std::vector<double> b0_weighted_averages(num_ewas, 0);
    std::vector<double> b0_weighted_average_errs(num_ewas, 0);

    std::vector<double> bs_weighted_averages(num_ewas, 0);
    std::vector<double> bs_weighted_average_errs(num_ewas, 0);


    // If 6 years, group each measurement by pairs of years. If 9 years,
    // group each measurement by triplet of years e.t.c.
    int adjusted_years = (num_years / 3) >= 2 ? 3 : num_years;
    adjusted_years = single_year_polarity ? num_years : adjusted_years;

    int num_measurements = cross_check ? num_scales : adjusted_years;

    for (unsigned i{0}; i < combined_properties.size(); i++)
    {
        std::vector<std::string> property = combined_properties[i];

        double weight = cross_check ? 1.0 : luminosities[property[0]];

        int ewa_index = (int) i / num_measurements;

        // std::cout << "B0 araw correction numer and denom for ";
        // for (std::string prop: property) {
        //   std::cout << prop << ", ";
        // }

        b0_correction_numerators[ewa_index] += b0_araw_corrections[i] * weight;
        b0_correction_denominators[ewa_index] += weight;
        b0_correction_stat_weighted_errors[ewa_index] += std::pow(b0_araw_correction_errs[i] * weight, 2);

        // std::cout << ": " << b0_correction_numerators[ewa_index] << ", "
        // << b0_correction_denominators[ewa_index] << "\n";

        bs_correction_numerators[ewa_index] += bs_araw_corrections[i] * weight;
        bs_correction_denominators[ewa_index] += weight;
        bs_correction_stat_weighted_errors[ewa_index] += std::pow(b0_araw_correction_errs[i] * weight, 2);

        b0_araw_ewa_numerators[ewa_index] += b0_araws[i] / (b0_araw_errs[i] * b0_araw_errs[i]);
        b0_araw_ewa_denominators[ewa_index] += 1.0 / (b0_araw_errs[i] * b0_araw_errs[i]);

        bs_araw_ewa_numerators[ewa_index] += bs_araws[i] / (bs_araw_errs[i] * bs_araw_errs[i]);
        bs_araw_ewa_denominators[ewa_index] += 1.0 / (bs_araw_errs[i] * bs_araw_errs[i]);


        // std::string for_string = cross_check ? (property[0] + " "
        // + property[1] + " for " + property[2]) :
        // property[0] + ", " + property[1];
    }

    for (int i{0}; i < num_ewas; i++)
    {
        b0_araw_error_weighted_averages[i] = b0_araw_ewa_numerators[i] / b0_araw_ewa_denominators[i];

        b0_araw_error_weighted_average_errs[i] = std::sqrt(1.0 / b0_araw_ewa_denominators[i]);

        b0_correction_lumi_weighted_averages[i] = b0_correction_numerators[i] / b0_correction_denominators[i];

        b0_correction_lumi_weighted_average_errs[i] = std::sqrt(b0_correction_stat_weighted_errors[i])
                                                      / b0_correction_denominators[i];

        bs_araw_error_weighted_averages[i] = bs_araw_ewa_numerators[i] / bs_araw_ewa_denominators[i];

        bs_araw_error_weighted_average_errs[i] = std::sqrt(1.0 / bs_araw_ewa_denominators[i]);

        bs_correction_lumi_weighted_averages[i] = bs_correction_numerators[i] / bs_correction_denominators[i];

        bs_correction_lumi_weighted_average_errs[i] = std::sqrt(bs_correction_stat_weighted_errors[i])
                                                      / bs_correction_denominators[i];

        b0_weighted_averages[i] = b0_araw_error_weighted_averages[i] + b0_correction_lumi_weighted_averages[i];

        b0_weighted_average_errs[i] = std::sqrt(
            std::pow(b0_araw_error_weighted_average_errs[i], 2)
            + std::pow(b0_correction_lumi_weighted_average_errs[i], 2)
        );

        bs_weighted_averages[i] = bs_araw_error_weighted_averages[i] + bs_correction_lumi_weighted_averages[i];

        bs_weighted_average_errs[i] = std::sqrt(
            std::pow(bs_araw_error_weighted_average_errs[i], 2)
            + std::pow(bs_correction_lumi_weighted_average_errs[i], 2)
        );
    }


    std::vector<double> b0_chi2s(num_ewas, 0);
    std::vector<double> b0_pvalues(num_ewas, 0);

    std::vector<double> bs_chi2s(num_ewas, 0);
    std::vector<double> bs_pvalues(num_ewas, 0);

    std::vector<double> b0_correction_chi2s(num_ewas, 0);
    std::vector<double> b0_correction_pvalues(num_ewas, 0);

    std::vector<double> bs_correction_chi2s(num_ewas, 0);
    std::vector<double> bs_correction_pvalues(num_ewas, 0);

    std::vector<double> b0_araw_chi2s(num_ewas, 0);
    std::vector<double> b0_araw_pvalues(num_ewas, 0);

    std::vector<double> bs_araw_chi2s(num_ewas, 0);
    std::vector<double> bs_araw_pvalues(num_ewas, 0);

    std::vector<std::vector<std::string>> chi2_properties(num_ewas);

    for (unsigned i{0}; i < b0_acps.size(); i++)
    {
        std::vector<std::string> property = combined_properties[i];
        int chi2_index = i / num_measurements;

        if (cross_check)
        {
            chi2_properties[chi2_index] = {property[1], property[2]};
        }
        else
        {
            chi2_properties[chi2_index] = {property[1]};
        }

        b0_chi2s[chi2_index] += std::pow((b0_acps[i] - b0_weighted_averages[chi2_index]), 2)
                                / std::pow(b0_acp_errs[i], 2);

        // std::cout << "B0 acp weighted average and correction chi2 for ";
        // for (std::string prop: property) {
        //   std::cout << prop << ", ";
        // }
        // std::cout << ": " << b0_weighted_averages[chi2_index]
        // <<  b0_chi2s[chi2_index] << "\n";

        bs_chi2s[chi2_index] += std::pow((bs_acps[i] - bs_weighted_averages[chi2_index]), 2)
                                / std::pow(bs_acp_errs[i], 2);

        b0_correction_chi2s[chi2_index] += std::pow(
                                               (b0_araw_corrections[i]
                                                - b0_correction_lumi_weighted_averages[chi2_index]),
                                               2
                                           )
                                           / std::pow(b0_araw_correction_errs[i], 2);

        bs_correction_chi2s[chi2_index] += std::pow(
                                               (bs_araw_corrections[i]
                                                - bs_correction_lumi_weighted_averages[chi2_index]),
                                               2
                                           )
                                           / std::pow(bs_araw_correction_errs[i], 2);

        b0_araw_chi2s[chi2_index] += std::pow((b0_araws[i] - b0_araw_error_weighted_averages[chi2_index]), 2)
                                     / std::pow(b0_araw_errs[i], 2);

        bs_araw_chi2s[chi2_index] += std::pow((bs_araws[i] - bs_araw_error_weighted_averages[chi2_index]), 2)
                                     / std::pow(bs_araw_errs[i], 2);
    }


    for (int i{0}; i < num_ewas; i++)
    {
        std::vector<std::string> property = chi2_properties[i];
        std::string for_string = cross_check ? (property[0] + ", " + property[1]) : property[0];

        b0_pvalues[i] = TMath::Prob(b0_chi2s[i], num_measurements - 1);

        std::cout << "B0 ACP P-Value and Chi2 for " << for_string << ": " << b0_pvalues[i] << ", "
                  << b0_chi2s[i] << "\n";
        std::cout << "Associated error weighted average: " << b0_weighted_averages[i] << " +/- "
                  << b0_weighted_average_errs[i] << "\n";

        bs_pvalues[i] = TMath::Prob(bs_chi2s[i], num_measurements - 1);

        std::cout << "Bs ACP P-Value and Chi2 for " << for_string << ": " << bs_pvalues[i] << ", "
                  << bs_chi2s[i] << "\n";
        std::cout << "Associated error weighted average: " << bs_weighted_averages[i] << " +/- "
                  << bs_weighted_average_errs[i] << "\n";

        b0_correction_pvalues[i] = TMath::Prob(b0_correction_chi2s[i], num_measurements - 1);

        std::cout << "\nB0 Araw correction P-Value and Chi2 for " << for_string << ": "
                  << b0_correction_pvalues[i] << ", " << b0_correction_chi2s[i] << "\n";

        std::cout << "Associated error weighted average: " << b0_correction_lumi_weighted_averages[i]
                  << " +/- " << b0_correction_lumi_weighted_average_errs[i] << "\n";

        bs_correction_pvalues[i] = TMath::Prob(bs_correction_chi2s[i], num_measurements - 1);

        std::cout << "Bs Araw correction P-Value and Chi2 for " << for_string << ": "
                  << bs_correction_pvalues[i] << ", " << bs_correction_chi2s[i] << "\n";

        std::cout << "Associated error weighted average: " << bs_correction_lumi_weighted_averages[i]
                  << " +/- " << bs_correction_lumi_weighted_average_errs[i] << "\n\n";

        b0_araw_pvalues[i] = TMath::Prob(b0_araw_chi2s[i], num_measurements - 1);

        std::cout << "B0 Araw P-Value and Chi2 for " << for_string << ": " << b0_araw_pvalues[i] << ", "
                  << b0_araw_chi2s[i] << "\n";
        std::cout << "Associated error weighted average: " << b0_araw_error_weighted_averages[i] << " +/- "
                  << b0_araw_error_weighted_average_errs[i] << "\n";

        bs_araw_pvalues[i] = TMath::Prob(bs_araw_chi2s[i], num_measurements - 1);

        std::cout << "Bs Araw P-Value and Chi2 for " << for_string << ": " << bs_araw_pvalues[i] << ", "
                  << bs_araw_chi2s[i] << "\n";
        std::cout << "Associated error weighted average: " << bs_araw_error_weighted_averages[i] << " +/- "
                  << bs_araw_error_weighted_average_errs[i] << "\n";
    }


    std::map<std::string, std::string> track_map = {
        {"P1", "K_{1,D_{\\text{s}}^{\\mp}}"},
        {"p1", "K_{1,D_{\\text{s}}^{\\mp}}"},
        {"P2", "K_{2,D_{\\text{s}}^{\\mp}}"},
        {"p2", "K_{2,D_{\\text{s}}^{\\mp}}"},
        {"Z1", "K_{D^{\\pm}}"},
        {"z1", "K_{D^{\\pm}}"}
    };

    std::vector<std::string> bin_labels(b0_acps.size(), "");
    for (unsigned i{0}; i < b0_acps.size(); i++)
    {
        std::vector<std::string> property = combined_properties[i];
        bin_labels[i] = "";
        if (cross_check)
        {
            bin_labels[i] += "\\text{";
            for (unsigned j{0}; j < property.size(); j++)
            {
                std::string prop = property[j];
                if (j < 2)
                {
                    boost::replace_all(prop, "_", " ");
                }
                bin_labels[i] += j < 2 ? prop + ", " : "} " + track_map[prop];
                if (j == 1)
                {
                    bin_labels[i].erase(bin_labels[i].size() - 2, bin_labels[i].size() - 1);
                }
            }
        }
        else
        {
            for (std::string prop : property)
            {
                bin_labels[i] += prop + ", ";
            }
            bin_labels[i].erase(bin_labels[i].size() - 2, bin_labels[i].size() - 1);
        }
    }

    std::string title = "\\text{A}_{\\text{raw}}(B^0) - "
                        "\\text{A}_{\\text{K}\\pi} "
                        "- \\text{A}_{\\text{PID}} - \\text{A}_{\\text{P}}(B^0) "
                        "- \\text{A}_{\\text{trigger}}";
    std::string filesafe_title = "corrected_b0_raw_asymmetry";

    plot_results_and_statistics(
        generic_inputs,
        tmva_info,
        {b0_acps, b0_acp_errs, b0_weighted_averages, b0_weighted_average_errs, b0_chi2s, b0_pvalues},
        bin_labels,
        chi2_properties,
        title,
        filesafe_title,
        num_measurements
    );

    title = "\\text{A}_{\\text{raw}}(B^0_{\\text{s}}) - "
            "\\text{A}_{\\text{K}\\pi} - \\text{A}_{\\text{PID}} "
            "- \\text{A}_{\\text{trigger}}";
    filesafe_title = "corrected_bs_raw_asymmetry";

    plot_results_and_statistics(
        generic_inputs,
        tmva_info,
        {bs_acps, bs_acp_errs, bs_weighted_averages, bs_weighted_average_errs, bs_chi2s, bs_pvalues},
        bin_labels,
        chi2_properties,
        title,
        filesafe_title,
        num_measurements
    );

    title = "- \\text{A}_{\\text{K}\\pi} "
            "- \\text{A}_{\\text{PID}} - \\text{A}_{\\text{P}}(B^0) "
            "- \\text{A}_{\\text{trigger}}";
    filesafe_title = "correction_to_b0_raw_asymmetry";

    plot_results_and_statistics(
        generic_inputs,
        tmva_info,
        {b0_araw_corrections,
         b0_araw_correction_errs,
         b0_correction_lumi_weighted_averages,
         b0_correction_lumi_weighted_average_errs,
         b0_correction_chi2s,
         b0_correction_pvalues},
        bin_labels,
        chi2_properties,
        title,
        filesafe_title,
        num_measurements
    );

    title = "-\\text{A}_{\\text{K}\\pi} - \\text{A}_{\\text{PID}} "
            "- \\text{A}_{\\text{trigger}}";
    filesafe_title = "correction_to_bs_raw_asymmetry";

    plot_results_and_statistics(
        generic_inputs,
        tmva_info,
        {bs_araw_corrections,
         bs_araw_correction_errs,
         bs_correction_lumi_weighted_averages,
         bs_correction_lumi_weighted_average_errs,
         bs_correction_chi2s,
         bs_correction_pvalues},
        bin_labels,
        chi2_properties,
        title,
        filesafe_title,
        num_measurements
    );

    title = "\\text{A}_{\\text{raw}}(B^0)";
    filesafe_title = "b0_raw_asymmetry";

    plot_results_and_statistics(
        generic_inputs,
        tmva_info,
        {b0_araws,
         b0_araw_errs,
         b0_araw_error_weighted_averages,
         b0_araw_error_weighted_average_errs,
         b0_araw_chi2s,
         b0_araw_pvalues},
        bin_labels,
        chi2_properties,
        title,
        filesafe_title,
        num_measurements
    );

    title = "\\text{A}_{\\text{raw}}(B^0_{\\text{s}})";
    filesafe_title = "bs_raw_asymmetry";

    plot_results_and_statistics(
        generic_inputs,
        tmva_info,
        {bs_araws,
         bs_araw_errs,
         bs_araw_error_weighted_averages,
         bs_araw_error_weighted_average_errs,
         bs_araw_chi2s,
         bs_araw_pvalues},
        bin_labels,
        chi2_properties,
        title,
        filesafe_title,
        num_measurements
    );
}

// B0pos = 0.5 * Y * (1 - acp)
// B0neg = 0.5 * Y * (1 + acp)
// B0pos/1-acp = B0neg/1+acp
// B0pos + acp * B0pos = B0neg - acp* B0neg
// acp(B0pos + B0neg) = B0neg - B0pos
// acp = (B0neg - B0pos)/(B0neg + B0pos)
