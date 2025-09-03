#include "kinematic_cross_checks.h"

#include "signal_plot_toolkit.h"
#include "simultaneous_objects.h"
#include "split_by_year_and_polarity.h"
#include "tmva_operations.h"

// Need to generalise these to enable collection and calculation for
// just magnet and polarity split also


std::vector<std::vector<double>> collect_kpi_asymmetry_vals(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::vector<std::string>> properties,
    std::vector<std::vector<std::string>> combined_properties,
    bool mc_or_data_collection,
    int& num_missing_files,
    bool resampling,
    int unique_seed,
    bool single_year_polarity,
    std::string gbr_weighting
)
{
    // Collecting the output values of the kpi asymmetry tool for each cross
    // check dataset to combine with b0 acp

    bool cross_check = generic_inputs._cross_check;
    int alternative_kpi = generic_inputs._alternative_kpi;
    std::string output_dir = generic_inputs._kpi_asymmetry_output_dir;

    int num_polarities = (int) tmva_info._specific_polarities.size();
    int num_years = mc_or_data_collection ? (int) tmva_info._mc_years.size()
                                          : (int) tmva_info._specific_years.size();

    int num_scales{5};
    int num_variables{2};
    int num_tracks{3};

    std::vector<double> kpi_asymmetries(properties.size());
    std::vector<double> kpi_asymmetry_errs(properties.size());

    int num_results = cross_check ? (num_scales * num_tracks * num_variables)
                                  : (num_polarities * ((num_years + 1) / 2));

    // If not cross checking, group results by pair of years
    int divider = cross_check ? num_polarities * num_years : 2;
    if ((mc_or_data_collection && !cross_check && tmva_info._mc_years.size() < 6)
        || (single_year_polarity && !cross_check))
    {
        num_results = num_polarities * num_years;
        divider = 1;
    }

    std::vector<double> combined_kpi_asymmetries(num_results);
    std::vector<double> combined_kpi_asymmetry_sums(num_results);
    std::vector<double> combined_kpi_asymmetry_sum_errs(num_results);
    std::vector<double> combined_kpi_asymmetry_errs(num_results);
    // Set to nothing if data
    std::string mc_string = mc_or_data_collection ? "_mc" : "";

    bool missing_files{false};
    std::vector<std::string> all_missing_files;

    // In fb^-1, for weighting correction combinations
    std::map<std::string, double> luminosities = generic_inputs._luminosities;
    double luminosity_errors{0.04};

    for (unsigned i{0}; i < properties.size(); i++)
    {
        std::vector<std::string> property = properties[i];
        std::string file_stem;
        if (cross_check)
        {
            file_stem = output_dir + property[0] + "_" + boost::algorithm::to_lower_copy(property[1]) + "_"
                        + property[2] + "_" + property[3] + "_FOR_" + property[4] + mc_string
                        + "_cluster_output/";
            std::cout << "Retrieving result for " << property[0] << ", " << property[1] << ", " << property[2]
                      << ", " << property[3] << " for " << property[4] << "\n";
        }
        else
        {
            if (mc_or_data_collection && tmva_info._mc_years.size() < 6)
            {
                file_stem = output_dir + property[0];
            }
            if (generic_inputs._gbr_kpi_asym)
            {
                std::string resample_string = resampling ? "_p3_ID_CB" + std::to_string(unique_seed + 1) : "";
                std::string alternative_kpi_string = "";
                if (alternative_kpi == 1)
                {
                    alternative_kpi_string = "_p1_p3";
                }
                else if (alternative_kpi == 2)
                {
                    alternative_kpi_string = "_p2_z3";
                }
                else if (gbr_weighting.compare("gbr_weight") != 0)
                {
                    alternative_kpi_string = "_z1_z2";
                }
                std::string gbr_weight_string = gbr_weighting.compare("gbr_weight") == 0 ? ""
                                                                                         : "_" + gbr_weighting;

                std::string small_string = (std::stoi(property[0]) > 2015) ? "small/" : "";

                file_stem = output_dir + property[0] + "_" + boost::algorithm::to_lower_copy(property[1])
                            + resample_string + gbr_weight_string + alternative_kpi_string + mc_string
                            + "_gbr_cluster_output/" + small_string + "500/0.1/4/";
            }
            else
            {
                file_stem = output_dir + property[0] + "_" + boost::algorithm::to_lower_copy(property[1])
                            + mc_string + "_cluster_output/";
            }
            std::cout << "Retrieving result for " << property[0] << ", " << property[1] << "\n";
        }

        std::string kpipi_file_check = (generic_inputs._gbr_kpi_asym && !cross_check)
                                           ? file_stem + "kpipi/output_kpipi.txt"
                                           : file_stem + "output_kpipi.txt";
        std::string kspi_file_check = (generic_inputs._gbr_kpi_asym && !cross_check)
                                          ? file_stem + "kspi/output_kspi.txt"
                                          : file_stem + "output_kspi.txt";

        // std::cout << "Reading files:\n" << kpipi_file_check << ",\n"
        // << kspi_file_check << "\n";

        std::string line;
        std::vector<std::string> line_vec;

        double kpipi_asymmetry, kpipi_asymmetry_err, kspi_asymmetry, kspi_asymmetry_err;

        int combined_result_index = (int) (i / divider);

        if (gSystem->AccessPathName(kpipi_file_check.c_str()))
        {
            std::cout << "Could not open file " << kpipi_file_check << "\n";

            missing_files = true;
            all_missing_files.push_back(kpipi_file_check);

            kpipi_asymmetry = 0;
            kpipi_asymmetry_err = 0;
            combined_kpi_asymmetries[combined_result_index] += 1e-10;
            combined_kpi_asymmetry_errs[combined_result_index] += 1e-10;
            if (!cross_check)
            {
                combined_kpi_asymmetry_sums[combined_result_index] += luminosities[property[0]];
                combined_kpi_asymmetry_sum_errs[combined_result_index] += std::pow(luminosity_errors, 2);
            }
            // std::cout << "Exiting...\n";

            // exit(0);
            continue;
        }
        else
        {
            std::ifstream kpipi_file(kpipi_file_check);
            getline(kpipi_file, line);
            std::istringstream ss(line);

            std::copy(
                std::istream_iterator<std::string>(ss),
                std::istream_iterator<std::string>(),
                std::back_inserter(line_vec)
            );

            std::string error;
            if (line_vec[1].compare("+/-") == 0)
            {
                error = line_vec[2];
            }
            else
            {
                error = line_vec[1];
            }

            kpipi_asymmetry = std::stod(line_vec[0]) / 100.0;
            kpipi_asymmetry_err = std::stod(error) / 100.0;

            kpipi_file.close();
            line_vec.clear();
        }

        if (gSystem->AccessPathName(kspi_file_check.c_str()))
        {
            std::cout << "Could not open file " << kspi_file_check << "\n";

            kspi_asymmetry = 0;
            kspi_asymmetry_err = 0;
            // std::cout << "Exiting...\n";

            // exit(0);
            continue;
        }
        else
        {
            std::ifstream kspi_file(kspi_file_check);

            getline(kspi_file, line);
            std::istringstream ss2(line);

            std::copy(
                std::istream_iterator<std::string>(ss2),
                std::istream_iterator<std::string>(),
                std::back_inserter(line_vec)
            );

            std::string error;
            if (line_vec[1].compare("+/-") == 0)
            {
                error = line_vec[2];
            }
            else
            {
                error = line_vec[1];
            }

            kspi_asymmetry = std::stod(line_vec[0]) / 100.0;
            kspi_asymmetry_err = std::stod(error) / 100.0;
        }
        double knought_asymmetry = -0.00054;
        double knought_error = 0.00014;

        kpi_asymmetries[i] = kpipi_asymmetry - kspi_asymmetry + knought_asymmetry;
        kpi_asymmetry_errs[i] = std::sqrt(
            (kpipi_asymmetry_err * kpipi_asymmetry_err) + (kspi_asymmetry_err * kspi_asymmetry_err)
            + (knought_error * knought_error)
        );

        std::cout << "Associated KPi Asymmetry: " << kpi_asymmetries[i] << " +/- " << kpi_asymmetry_errs[i]
                  << "\n";

        if (cross_check)
        {
            combined_kpi_asymmetries[combined_result_index] += kpi_asymmetries[i];
            combined_kpi_asymmetry_errs[combined_result_index] += std::pow(
                (kpi_asymmetry_errs[i] / (1.0 * divider)),
                2
            );
        }
        else
        {
            double product{kpi_asymmetries[i] * luminosities[property[0]]};
            double product_uncertainty = product
                                         * std::sqrt(
                                             std::pow(kpi_asymmetry_errs[i] / kpi_asymmetries[i], 2)
                                             + std::pow(luminosity_errors / luminosities[property[0]], 2)
                                         );

            combined_kpi_asymmetries[combined_result_index] += product;
            combined_kpi_asymmetry_sums[combined_result_index] += luminosities[property[0]];
            combined_kpi_asymmetry_sum_errs[combined_result_index] += std::pow(luminosity_errors, 2);
            combined_kpi_asymmetry_errs[combined_result_index] += std::pow(product_uncertainty, 2);
        }
    }

    if (missing_files)
    {
        std::cout << "Missing files:\n";
        int inputs_size = cross_check ? 5 : 2;
        int start_index = output_dir.size();

        std::vector<std::string> years = mc_or_data_collection ? tmva_info._mc_years
                                                               : tmva_info._specific_years;
        std::vector<std::string> scales = {"LOW", "LOW_MEDIUM", "MEDIUM", "HIGH_MEDIUM", "HIGH"};
        std::vector<std::string> tracks = {"P1", "P2", "Z1"};
        std::vector<std::vector<int>> all_inputs(all_missing_files.size());

        for (unsigned i{0}; i < all_missing_files.size(); i++)
        {
            std::vector<int> inputs(inputs_size, 0);
            std::string filename = all_missing_files[i].substr(start_index, all_missing_files.size() - start_index);

            std::vector<std::string> split;
            boost::split(split, filename, boost::is_any_of("_"));
            std::string year = split[0];

            inputs[0] = std::find(years.begin(), years.end(), year) - years.begin();

            std::string polarity = split[1];

            inputs[1] = split[1].compare("magup") == 0 ? 0 : 1;

            if (cross_check)
            {
                std::string scale;
                int index_add{0};
                if (split[3].compare("MEDIUM") == 0)
                {
                    scale = split[2] + "_" + split[3];
                    std::cout << "Scale: " << scale << "\n";
                    index_add = 1;
                }
                else
                {
                    scale = split[2];
                }
                inputs[2] = std::find(scales.begin(), scales.end(), scale) - scales.begin();
                std::string variable = split[3 + index_add];
                inputs[3] = variable.compare("PT") == 0 ? 0 : 1;
                std::string track = split[5 + index_add];
                inputs[4] = std::find(tracks.begin(), tracks.end(), track) - tracks.begin();
            }

            all_inputs[i] = inputs;
            std::cout << all_missing_files[i] << "\n";
        }
        std::cout << "------------------\n";
        std::cout << "Condor commands: \n";

        for (unsigned i{0}; i < all_inputs.size(); i++)
        {
            std::cout << "/afs/cern.ch/work/j/jhorswil/BDD_analysis/"
                         "condor_scripts/condor_forEach /afs/cern.ch/work/j/jhorswil"
                         "/BDD_analysis/AsymmetryTools/projects/KPiTwoTrackAsymmetry/"
                         "execution_scripts/"
                      << (mc_or_data_collection ? "mc_" : "") << "kpi_execution_script.sh ";
            for (int j{0}; j < inputs_size; j++)
            {
                std::cout << all_inputs[i][j] << ((j != inputs_size - 1) ? " ::: " : "");
            }
            std::cout << "\n";
            num_missing_files++;
        }

        if (!resampling && gbr_weighting.compare("gbr_weight") == 0)
        {
            exit(0);
        }
    }

    // std::cout << "num_results: " << num_results
    // << ", num combined properties: " << combined_properties.size() << "\n";
    for (int i{0}; i < num_results; i++)
    {
        std::vector<std::string> property = combined_properties[i];
        if (cross_check)
        {
            combined_kpi_asymmetries[i] /= divider;
            combined_kpi_asymmetry_errs[i] = std::sqrt(combined_kpi_asymmetry_errs[i]);

            std::cout << "Final corresponding combined asymmetry for " << property[0] << " " << property[1]
                      << " for " << property[2] << ":";
        }
        else
        {
            double final_kpi_asymmetry = combined_kpi_asymmetries[i] / combined_kpi_asymmetry_sums[i];
            // Final stage of w_i sum error prop
            combined_kpi_asymmetry_sum_errs[i] = std::sqrt(combined_kpi_asymmetry_sum_errs[i]);
            // Final stage of  w_i * A(KPi)_i sum error prop
            combined_kpi_asymmetry_errs[i] = std::sqrt(combined_kpi_asymmetry_errs[i]);
            // Final stage of \sum_i w_i * A(KPi) / w_i
            combined_kpi_asymmetry_errs
                [i] = final_kpi_asymmetry
                      * std::sqrt(
                          std::pow(combined_kpi_asymmetry_errs[i] / combined_kpi_asymmetries[i], 2)
                          + std::pow(combined_kpi_asymmetry_sum_errs[i] / combined_kpi_asymmetry_sums[i], 2)
                      );
            // Reassigning to final value
            combined_kpi_asymmetries[i] = final_kpi_asymmetry;

            // std::cout << "Final corresponding combined asymmetry for "
            // << property[0] << ", " << property[1] << ":";
        }

        // std::cout << combined_kpi_asymmetries[i] << " +/- "
        // << combined_kpi_asymmetry_errs[i] << "\n";
    }


    return {combined_kpi_asymmetries, combined_kpi_asymmetry_errs};
}

void plot_results_and_statistics(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::vector<double>> cross_check_inputs,
    std::vector<std::string> bin_labels,
    std::vector<std::vector<std::string>> chi2_properties,
    std::string title,
    std::string filesafe_title,
    int num_measurements
)
{
    // Plotting measurement cross check with nominal values, chi2s and pvalues

    std::vector<double> results = cross_check_inputs[0];
    std::vector<double> result_errs = cross_check_inputs[1];
    std::vector<double> error_weighted_averages = cross_check_inputs[2];
    std::vector<double> error_weighted_average_errs = cross_check_inputs[3];
    std::vector<double> chi2s = cross_check_inputs[4];
    std::vector<double> pvalues = cross_check_inputs[5];

    TH1D* result_histogram = new TH1D(
        "result_hist",
        "\\text{Subset }A_{\\text{CP}}",
        results.size(),
        0,
        results.size()
    );

    result_histogram->SetYTitle(title.c_str());
    result_histogram->SetStats(kFALSE);
    result_histogram->SetFillStyle(3345);
    result_histogram->SetLineWidth(2);
    result_histogram->SetLineColor(9);
    result_histogram->SetMarkerColor(1);
    result_histogram->SetMarkerSize(4);
    result_histogram->GetXaxis()->LabelsOption("v");
    double min = *min_element(
        results.begin(),
        results.end() - *max_element(result_errs.begin(), result_errs.end())
    );
    double max = *max_element(results.begin(), results.end())
                 + *max_element(result_errs.begin(), result_errs.end());

    std::vector<int> colours((int) error_weighted_averages.size());

    int colour_counter{0};
    for (int i{0}; i < 49; i++)
    {
        if (colour_counter > (int) colours.size() - 1)
        {
            break;
        }
        if ((i > 1 && i < 10) || (i > 27 && i < 33) || (i == 38) || (i > 40))
        {
            colours[colour_counter] = i;
            colour_counter++;
        }

        if (i == 48)
        {
            i = 0;
        }
    }

    std::vector<TH1D*> nominal_values(error_weighted_averages.size());
    std::map<std::string, std::string> track_map = {
        {"P1", "K_{1,D_{\\text{s}}^{\\mp}}"},
        {"p1", "K_{1,D_{\\text{s}}^{\\mp}}"},
        {"P2", "K_{2,D_{\\text{s}}^{\\mp}}"},
        {"p2", "K_{2,D_{\\text{s}}^{\\mp}}"},
        {"Z1", "K_{D^{\\pm}}"},
        {"z1", "K_{D^{\\pm}}"}
    };

    for (unsigned i{0}; i < error_weighted_averages.size(); i++)
    {
        std::vector<std::string> properties = chi2_properties[i];
        std::string category;
        std::string cat_lab{""};
        if (generic_inputs._cross_check)
        {
            for (unsigned j{0}; j < properties.size(); j++)
            {
                cat_lab += j == 0 ? "\\text{" + properties[j] + ", }" : track_map[properties[j]];
            }
            category += cat_lab;
        }
        else
        {
            for (std::string prop : properties)
            {
                cat_lab += prop + ", ";
            }
            cat_lab.erase(cat_lab.size() - 2, cat_lab.size() - 1);
            category += ("\\text{" + cat_lab + "}");
        }

        category += "\\text{ nominal value}";

        nominal_values[i] = new TH1D(
            ("nominal_value_" + std::to_string(i)).c_str(),
            category.c_str(),
            results.size(),
            0,
            results.size()
        );
        nominal_values[i]->SetYTitle(title.c_str());
        nominal_values[i]->SetStats(kFALSE);
        nominal_values[i]->SetFillStyle(3354);
        nominal_values[i]->SetLineWidth(2);
        nominal_values[i]->SetMarkerColor(kWhite);
        nominal_values[i]->SetLineColor(colours[i]);
        nominal_values[i]->SetLineStyle(7);
    }

    for (unsigned i{1}; i <= results.size(); i++)
    {
        result_histogram->SetBinError(i, result_errs[i - 1]);
        result_histogram->SetBinContent(i, results[i - 1]);
        result_histogram->GetXaxis()->SetBinLabel(i, bin_labels[i - 1].c_str());

        int ewa_index = (int) (i - 1) / num_measurements;

        for (unsigned j{0}; j < nominal_values.size(); j++)
        {
            if ((int) j != ewa_index)
            {
                nominal_values[j]->SetBinError(i, 1e-8);
                nominal_values[j]->SetBinContent(i, min - fabs(max - min));
            }
        }

        // nominal_values[ewa_index]->SetBinError(i,
        // error_weighted_average_errs[ewa_index]);
        nominal_values[ewa_index]->SetBinError(i, 0);
        nominal_values[ewa_index]->SetBinContent(i, error_weighted_averages[ewa_index]);
        nominal_values[ewa_index]->GetXaxis()->SetBinLabel(i, bin_labels[i - 1].c_str());

        nominal_values[ewa_index]->GetXaxis()->LabelsOption("v");
    }

    result_histogram->GetXaxis()->LabelsOption("v");

    TCanvas* canvas = new TCanvas("canvas", title.c_str(), 0, 0, 2560, 1440);
    canvas->cd();
    canvas->SetBottomMargin(0.3);
    result_histogram->Draw("E1, X0");

    for (unsigned i{0}; i < nominal_values.size(); i++)
    {
        nominal_values[i]->Draw("E1, SAME");
    }

    canvas->Modified();
    canvas->Update();
    // canvas->SetRealAspectRatio();
    double min_x, min_y, max_x, max_y;
    canvas->GetRange(min_x, min_y, max_x, max_y);

    TPaveText* pt = new TPaveText(min_x, min_y, max_x, max_y);

    // std::cout << "Min max xy: " << min_x << "," << min_y << "," << max_x
    // << "," << max_y << "\n";

    pt->SetTextSize(0.021);
    pt->SetFillStyle(0);

    for (unsigned i{0}; i < error_weighted_averages.size(); i++)
    {
        std::stringstream chi2;
        chi2 << std::fixed << std::setprecision(3) << chi2s[i];
        std::stringstream pvalue;
        pvalue << std::fixed << std::setprecision(3) << pvalues[i];

        int minbin = i * num_measurements + 1;
        int maxbin = minbin + (num_measurements - 1);
        double xpos = ((result_histogram->GetXaxis()->GetBinCenter(minbin) - min_x)
                       + (result_histogram->GetXaxis()->GetBinCenter(maxbin) - min_x))
                      / (2 * (max_x - min_x));
        pt->AddText(
            xpos,
            0.7 - (i * 0.05),
            ("\\chi^{2}\\text{ = }" + chi2.str() + "\\text{, P-value = }" + pvalue.str()).c_str()
        );
    }

    pt->Draw();

    std::string canvas_dir = generic_inputs.get_plot_directory();
    TLegend* leg = gPad->BuildLegend(0.71, 0.71, 0.9, 0.9, "");
    leg->SetTextSize(0.021);

    canvas->SetTitle(title.c_str());
    canvas->SaveAs((canvas_dir + filesafe_title + ".tex").c_str());
    canvas->SaveAs((canvas_dir + filesafe_title + ".C").c_str());
    canvas->SaveAs((canvas_dir + filesafe_title + ".svg").c_str());

    delete pt;
    delete canvas;
    delete result_histogram;
    for (TH1D* hist : nominal_values)
    {
        delete hist;
    }
}

void collect_and_process_global_araw_adet_result(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::vector<std::string>> properties,
    std::vector<std::vector<std::string>> combined_properties,
    std::vector<std::string> all_paths,
    bool mc_or_data_collection
)
{
    // Collate and average the akpi results, calculate araw for all mc/data
    // with optimal selection applied, calculate blinded araw - akpi

    std::string uc_data_type = mc_or_data_collection ? "MC" : "DATA";
    std::string data_type = mc_or_data_collection ? "MC" : "Data";
    std::cout << "\n\n\n ############### PROCESSING " << uc_data_type
              << " FOR AKPI REWEIGHTING #############\n\n\n";

    int num_missing_values{0};

    // Collecting values for each individual year and polarity
    std::vector<std::vector<double>> combined_kpi_asymmetry_results = collect_kpi_asymmetry_vals(
        generic_inputs,
        tmva_info,
        properties,
        combined_properties,
        mc_or_data_collection,
        num_missing_values,
        false,
        0,
        true
    );

    // double akpi{0};
    // double akpi_err{0};

    // int num_results = (int)combined_kpi_asymmetry_results[0].size();
    // for (int i{0}; i < num_results; i++) {
    //   akpi += combined_kpi_asymmetry_results[0][i];
    //   akpi_err += std::pow(combined_kpi_asymmetry_results[1][i], 2);
    // }

    // akpi /= num_results;
    // akpi_err = std::sqrt(akpi_err);
    // akpi_err /= num_results;

    generic_inputs._mc_ntuple_paths.clear();
    generic_inputs._rd_ntuple_paths.clear();

    if (mc_or_data_collection)
    {
        for (unsigned i{0}; i < all_paths.size(); i++)
        {
            boost::replace_all(all_paths[i], "_MC_", "_RD_");
        }
    }

    std::vector<double> araw_minus_akpis(all_paths.size(), 0);
    std::vector<double> araw_minus_akpi_errs(all_paths.size(), 0);

    double error_weighted_average_asymmetry{0};
    double error_weighted_asymmetry_err{0};

    for (unsigned i{0}; i < all_paths.size(); i++)
    {
        generic_inputs._rd_ntuple_paths = {all_paths[i]};

        // Always obtain araw from data
        generic_inputs._mc_or_rd = false;
        // Use above path for fit
        generic_inputs._data_collection_option = 0;

        simultaneous_objects* sim_objects = new simultaneous_objects(generic_inputs, tmva_info);

        sim_objects->fit_pdfs(generic_inputs);

        double araw = sim_objects->get_shared_params()->_acp_b0->getValV();
        double araw_err = sim_objects->get_shared_params()->_acp_b0->getError();

        araw_minus_akpis[i] = araw - combined_kpi_asymmetry_results[0][i];
        araw_minus_akpi_errs[i] = std::sqrt(
            std::pow(araw_err, 2) + std::pow(combined_kpi_asymmetry_results[1][i], 2)
        );

        error_weighted_average_asymmetry += araw_minus_akpis[i] / std::pow(araw_minus_akpi_errs[i], 2);

        error_weighted_asymmetry_err += 1.0 / std::pow(araw_minus_akpi_errs[i], 2);

        std::cout << "For " << all_paths[i] << "\n using " << data_type
                  << " for AKPi reweighting, filtered"
                     " by optimal selection:\n";
        std::cout << "Blinded Araw - AKPi: " << araw_minus_akpis[i] << " +/- " << araw_minus_akpi_errs[i]
                  << "\n";
    }

    error_weighted_average_asymmetry /= error_weighted_asymmetry_err;
    error_weighted_asymmetry_err = std::sqrt(1.0 / error_weighted_asymmetry_err);

    std::cout << "Araw - AKPi: " << error_weighted_average_asymmetry << " +/- "
              << error_weighted_asymmetry_err << "\n";
}

void collect_and_process_araw_adet_results(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::vector<std::string>> properties,
    std::vector<std::vector<std::string>> combined_properties,
    std::vector<std::string> all_paths,
    bool mc_or_data_collection,
    int divisor,
    int num_polarities,
    int num_years,
    int num_variables,
    int num_tracks,
    int num_scales,
    bool single_year_polarity
)
{
    // Calculate araw for each subset of data.
    // Retrieve AKPi asymmetry tool output. Process and plot

    std::string uc_data_type = mc_or_data_collection ? "MC" : "DATA";
    std::string data_type = mc_or_data_collection ? "MC" : "Data";
    std::cout << "\n\n\n ############### PROCESSING " << uc_data_type
              << " FOR AKPI REWEIGHTING #############\n\n\n";

    std::cout << "\nDisclaimer: data is always used to obtain Araw. "
                 "The only thing that varies is using MC or data as inputs for the "
                 "KPiAsymmetryTool.\n";

    std::vector<double> b0_acps(combined_properties.size(), 0);
    std::vector<double> b0_acp_errs(combined_properties.size(), 0);

    int num_missing_values{0};
    std::vector<std::vector<double>> combined_kpi_asymmetry_results = collect_kpi_asymmetry_vals(
        generic_inputs,
        tmva_info,
        properties,
        combined_properties,
        mc_or_data_collection,
        num_missing_values,
        false,
        0,
        single_year_polarity
    );

    bool cross_check = generic_inputs._cross_check;

    if (mc_or_data_collection)
    {
        for (unsigned i{0}; i < all_paths.size(); i++)
        {
            boost::replace_all(all_paths[i], "_MC_", "_RD_");
        }
    }

    // std::cout << "Combined properties size, all_paths size, divisor: "
    // << combined_properties.size() << ", " << all_paths.size() << ", "
    // << divisor << "\n";

    std::cout << "Paths:\n";
    for (unsigned i{0}; i < all_paths.size(); i++)
    {
        std::cout << all_paths[i] << "\n";
    }

    divisor = (single_year_polarity && !cross_check) ? 1 : divisor;

    for (unsigned i{0}; i < combined_properties.size(); i++)
    {
        // std::cout << "Divisor, mc_or_data_collection, cross_check: " << divisor
        // << ", " << mc_or_data_collection << ", " << cross_check << "\n";
        generic_inputs._rd_ntuple_paths = std::vector<std::string>(divisor, "");

        for (int j{0}; j < divisor; j++)
        {
            // std::cout << i << ", " << j << "\n";
            generic_inputs._rd_ntuple_paths[j] = all_paths[i * divisor + j];
        }

        // Always obtain araw from data
        generic_inputs._mc_or_rd = false;
        generic_inputs._data_collection_option = cross_check ? 1 : 0;

        simultaneous_objects* sim_objects = new simultaneous_objects(generic_inputs, tmva_info);

        sim_objects->fit_pdfs(generic_inputs);

        b0_acps[i] = sim_objects->get_shared_params()->_acp_b0->getValV();
        b0_acp_errs[i] = sim_objects->get_shared_params()->_acp_b0->getError();
    }

    std::cout << "B0 Araws:\n";
    for (unsigned i{0}; i < combined_properties.size(); i++)
    {
        std::vector<std::string> property = combined_properties[i];
        std::string for_string = cross_check ? (property[0] + " " + property[1] + " for " + property[2])
                                             : property[0] + ", " + property[1];

        std::cout << for_string << ":\n" << b0_acps[i] << " +/- " << b0_acp_errs[i] << "\n";
    }

    if (cross_check)
    {
        std::cout << "Results for all years, polarities split by "
                     "kinematic distribution. Singular self consistency chi2 for all "
                     "regional kinematic measurements.\n";
    }
    else
    {
        std::cout << "Results for groups of two years, per polarity. "
                     "Self consistency chi2's for each polarity.\n";
    }

    // One for each track variable combination for kinematic split,
    // two for polarity split (one per polarity)
    int num_ewas = cross_check ? (num_variables * num_tracks) : num_polarities;

    std::vector<double> ewa_numerators(num_ewas, 0);
    std::vector<double> ewa_denominators(num_ewas, 0);

    // std::vector<double> ewa_araw_numerators(num_ewas, 0);
    // std::vector<double> ewa_araw_denominators(num_ewas, 0);

    // std::vector<double> ewa_akpi_numerators(num_ewas, 0);
    // std::vector<double> ewa_akpi_denominators(num_ewas, 0);

    std::vector<double> error_weighted_averages(num_ewas, 0);
    std::vector<double> error_weighted_average_errs(num_ewas, 0);

    // std::vector<double> error_weighted_araw_averages(num_ewas, 0);
    // std::vector<double> error_weighted_araw_average_errs(num_ewas, 0);

    // std::vector<double> error_weighted_akpi_averages(num_ewas, 0);
    // std::vector<double> error_weighted_akpi_average_errs(num_ewas, 0);

    std::vector<double> results(combined_properties.size(), 0);
    std::vector<double> result_errs(combined_properties.size(), 0);

    int num_measurements = cross_check ? num_scales : (num_years + 1) / 2;
    if ((mc_or_data_collection && tmva_info._mc_years.size() < 6) || (!cross_check && single_year_polarity))
    {
        num_measurements = cross_check ? num_scales : num_years;
    }

    for (unsigned i{0}; i < combined_properties.size(); i++)
    {
        std::vector<std::string> property = combined_properties[i];
        int ewa_index = (int) i / num_measurements;

        double akpi = combined_kpi_asymmetry_results[0][i];
        double akpi_err = combined_kpi_asymmetry_results[1][i];

        results[i] = b0_acps[i] - akpi;
        result_errs[i] = std::sqrt((b0_acp_errs[i] * b0_acp_errs[i]) + (akpi_err * akpi_err));

        double ewa_numerator = results[i] / (result_errs[i] * result_errs[i]);
        double ewa_denominator = 1 / (result_errs[i] * result_errs[i]);

        ewa_numerators[ewa_index] += ewa_numerator;
        ewa_denominators[ewa_index] += ewa_denominator;

        // ewa_numerator =
        // b0_acps[i] / (b0_acp_errs[i] * b0_acp_errs[i]);
        // ewa_denominator = 1 / (b0_acp_errs[i] * b0_acp_errs[i]);

        // ewa_araw_numerators[ewa_index] += ewa_numerator;
        // ewa_araw_denominators[ewa_index] += ewa_denominator;

        // ewa_numerator = akpi / (akpi_err * akpi_err);
        // ewa_denominator = 1 / (akpi_err * akpi_err);

        // ewa_akpi_numerators[ewa_index] += ewa_numerator;
        // ewa_akpi_denominators[ewa_index] += ewa_denominator;

        std::string for_string = cross_check ? (property[0] + " " + property[1] + " for " + property[2])
                                             : property[0] + ", " + property[1];

        std::cout << "Araw - AKPi for " << for_string << ":\n"
                  << results[i] << " +/- " << result_errs[i] << "\n";
    }

    for (int i{0}; i < num_ewas; i++)
    {
        error_weighted_averages[i] = ewa_numerators[i] / ewa_denominators[i];
        error_weighted_average_errs[i] = 1.0 / ewa_denominators[i];
        std::cout << "Error weighted average: " << error_weighted_averages[i] << " +/- "
                  << error_weighted_average_errs[i] << "\n";

        // error_weighted_araw_averages[i] = ewa_araw_numerators[i]
        // / ewa_araw_denominators[i];
        // error_weighted_araw_average_errs[i] = 1.0 / ewa_araw_denominators[i];

        // error_weighted_akpi_averages[i] = ewa_akpi_numerators[i]
        // / ewa_akpi_denominators[i];
        // error_weighted_akpi_average_errs[i] = 1.0 / ewa_akpi_denominators[i];
    }

    // Chi2 and pvalue
    std::vector<double> chi2s(num_ewas, 0);
    std::vector<double> pvalues(num_ewas, 0);

    // std::vector<double> araw_chi2s(num_ewas, 0);
    // std::vector<double> araw_pvalues(num_ewas, 0);

    // std::vector<double> akpi_chi2s(num_ewas, 0);
    // std::vector<double> akpi_pvalues(num_ewas, 0);
    std::vector<std::vector<std::string>> chi2_properties(num_ewas);

    for (unsigned i{0}; i < results.size(); i++)
    {
        std::vector<std::string> property = combined_properties[i];
        int chi2_index = (int) i / num_measurements;

        double chi2_addition = std::pow((results[i] - error_weighted_averages[chi2_index]), 2)
                               / std::pow(result_errs[i], 2);

        chi2s[chi2_index] += chi2_addition;
        if (cross_check)
        {
            chi2_properties[chi2_index] = {property[1], property[2]};
        }
        else
        {
            chi2_properties[chi2_index] = {property[1]};
        }

        // chi2_addition = std::pow((b0_acps[i]
        // - error_weighted_araw_averages[chi2_index]), 2)
        // / std::pow(b0_acp_errs[i], 2);

        // araw_chi2s[chi2_index] += chi2_addition;

        // double akpi = combined_kpi_asymmetry_results[0][i];
        // double akpi_err = combined_kpi_asymmetry_results[1][i];

        // chi2_addition = std::pow((akpi
        // - error_weighted_akpi_averages[chi2_index]), 2)
        // / std::pow(akpi_err, 2);

        // akpi_chi2s[chi2_index] += chi2_addition;
    }

    std::cout << "\n\n\n ############### STILL PROCESSING " << uc_data_type
              << " FOR AKPI REWEIGHTING #############\n\n\n";

    for (int i{0}; i < num_ewas; i++)
    {
        std::vector<std::string> property = chi2_properties[i];
        int num_measurements_minus_dof = num_measurements - 1;

        pvalues[i] = TMath::Prob(chi2s[i], num_measurements_minus_dof);
        // araw_pvalues[i] = TMath::Prob(araw_chi2s[i],
        // num_measurements_minus_dof);
        // akpi_pvalues[i] = TMath::Prob(akpi_chi2s[i],
        // num_measurements_minus_dof);

        std::string for_string = cross_check ? (property[0] + ", " + property[1]) : property[0];
        std::cout << "P-Value and Chi2 for " << for_string << ": " << pvalues[i] << ", " << chi2s[i] << "\n";
    }


    std::vector<std::string> bin_labels(results.size(), "");
    std::map<std::string, std::string> track_map = {
        {"P1", "K_{1,D_{\\text{s}}^{\\mp}}"},
        {"p1", "K_{1,D_{\\text{s}}^{\\mp}}"},
        {"P2", "K_{2,D_{\\text{s}}^{\\mp}}"},
        {"p2", "K_{2,D_{\\text{s}}^{\\mp}}"},
        {"Z1", "K_{D^{\\pm}}"},
        {"z1", "K_{D^{\\pm}}"}
    };

    for (unsigned i{0}; i < results.size(); i++)
    {
        std::vector<std::string> property = combined_properties[i];
        bin_labels[i] = "";
        for (std::string prop : property)
        {
            bin_labels[i] += cross_check ? track_map[prop] + ", " : prop + ", ";
        }
        bin_labels[i].erase(bin_labels[i].size() - 2, bin_labels[i].size() - 1);
    }

    std::string filesafe_datatype = boost::algorithm::to_lower_copy(data_type);

    std::string title = "\\text{A}_{\\text{raw}} - \\text{A}_{"
                        "\\text{K}\\pi}";
    std::string filesafe_title = "araw_minus_adet_" + filesafe_datatype;

    plot_results_and_statistics(
        generic_inputs,
        tmva_info,
        {results, result_errs, error_weighted_averages, error_weighted_average_errs, chi2s, pvalues},
        bin_labels,
        chi2_properties,
        title,
        filesafe_title,
        num_measurements
    );

    // title = "\\text{A}_{\\text{raw}}";
    // filesafe_title = "araw_" + filesafe_datatype;

    // plot_results_and_statistics(generic_inputs, tmva_info, {b0_acps,
    // b0_acp_errs, error_weighted_araw_averages,
    // error_weighted_araw_average_errs, araw_chi2s, araw_pvalues},
    // bin_labels, chi2_properties, title, filesafe_title, num_measurements);

    // title = "\\text{A}_{\\text{K}\\pi}";
    // filesafe_title = "akpi_" + filesafe_datatype;

    // plot_results_and_statistics(generic_inputs, tmva_info,
    // {combined_kpi_asymmetry_results[0],
    // combined_kpi_asymmetry_results[1], error_weighted_akpi_averages,
    // error_weighted_akpi_average_errs, akpi_chi2s, akpi_pvalues},
    // bin_labels, chi2_properties, title, filesafe_title, num_measurements);
}

void araw_minus_adet(input_data generic_inputs, tmva_objects tmva_info)
{
    // Fitting to data split by year, polarity, variable bin scale (low,
    // medium, high), variable being cut into bins, track being binned by that
    // variable. E.g, 2011, MagDown, Low p1_PT bin. Combing b0 acp with the
    // kpi asymmetry and comparing the values

    bool cross_check = generic_inputs._cross_check;

    int num_mc_years = (int) tmva_info._mc_years.size();
    int num_data_years = (int) tmva_info._specific_years.size();
    int num_polarities = (int) tmva_info._specific_polarities.size();

    std::vector<std::string> variables = {"PT", "ETA"};
    std::vector<std::string> tracks = {"P1", "P2", "Z1"};
    std::vector<std::string> scales = {"LOW", "LOW_MEDIUM", "MEDIUM", "HIGH_MEDIUM", "HIGH"};

    int num_variables = (int) variables.size();
    int num_tracks = (int) tracks.size();
    int num_scales = (int) scales.size();

    int data_divisor{1};
    int mc_divisor{1};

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
        data_divisor = num_data_years * num_polarities;
        mc_divisor = num_mc_years * num_polarities;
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
        data_divisor = 2;
        mc_divisor = tmva_info._mc_years.size() < 6 ? 1 : 2;
    }

    std::vector<std::string> all_data_paths = generic_inputs._rd_ntuple_paths;
    std::vector<std::string> all_mc_paths = generic_inputs._mc_ntuple_paths;

    if (generic_inputs._data_collection_option == 2)
    {
        collect_and_process_global_araw_adet_result(
            generic_inputs,
            tmva_info,
            mc_properties,
            combined_mc_properties,
            all_mc_paths,
            true
        );

        collect_and_process_global_araw_adet_result(
            generic_inputs,
            tmva_info,
            data_properties,
            combined_data_properties,
            all_data_paths,
            false
        );
    }
    else
    {
        collect_and_process_araw_adet_results(
            generic_inputs,
            tmva_info,
            mc_properties,
            combined_mc_properties,
            all_mc_paths,
            true,
            mc_divisor,
            num_polarities,
            num_mc_years,
            num_variables,
            num_tracks,
            num_scales
        );

        collect_and_process_araw_adet_results(
            generic_inputs,
            tmva_info,
            data_properties,
            combined_data_properties,
            all_data_paths,
            false,
            data_divisor,
            num_polarities,
            num_data_years,
            num_variables,
            num_tracks,
            num_scales
        );
    }
}

void araw_minus_adet_single_year_polarity(input_data generic_inputs, tmva_objects tmva_info)
{
    // Fitting to data split by year, polarity, variable bin scale (low,
    // medium, high), variable being cut into bins, track being binned by that
    // variable. E.g, 2011, MagDown, Low p1_PT bin. Combing b0 acp with the
    // kpi asymmetry and comparing the values

    int num_mc_years = (int) tmva_info._mc_years.size();
    int num_polarities = (int) tmva_info._specific_polarities.size();

    int mc_divisor{1};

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
    // Pairs of years

    std::vector<std::string> all_data_paths = generic_inputs._rd_ntuple_paths;
    std::vector<std::string> all_mc_paths = generic_inputs._mc_ntuple_paths;

    collect_and_process_araw_adet_results(
        generic_inputs,
        tmva_info,
        mc_properties,
        combined_mc_properties,
        all_mc_paths,
        true,
        mc_divisor,
        num_polarities,
        num_mc_years,
        2,
        3,
        3,
        true
    );

    // collect_and_process_araw_adet_results(
    // generic_inputs, tmva_info, data_properties, combined_data_properties,
    // all_data_paths, false, data_divisor, num_polarities,
    // num_data_years, num_variables, num_tracks, num_scales, true);
}