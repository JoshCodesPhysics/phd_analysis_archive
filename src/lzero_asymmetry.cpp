#include "lzero_asymmetry.h"

#include "split_by_year_and_polarity.h"
#include "tmva_operations.h"

void count_lzero_hadron_tos_passes(input_data generic_inputs, tmva_objects tmva_info)
{
    // Split L0 decision into three categories from decay products
    // K^+K^-pi^-, K^+pi^-pi^+ :
    // 1) TOS(pi^+ pi^-) -> p3, z3
    // 2) TOS(K^+K^-) && !TOS(pi^+ pi^-) -> p1, p2 and p3, z3
    // 3) TOS(K^+\pi^-) && !(TOS(K^+K^-) || TOS(pi^+ pi^-)) -> z1, z2
    // and p1, p2 and p3, z3
    // Then display how many events pass each category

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
    // collect_all_ntuple_paths(generic_inputs, tmva_info);

    ROOT::RDataFrame rdf(generic_inputs._decay_tree, generic_inputs._mc_ntuple_paths);

    // Ignore this, the above three and the Hadron decision TOS and the L0
    // Global TIS matter the most
    std::string b0_sum{""};
    for (unsigned i{0}; i < generic_inputs._pidgen_tracks.size(); i++)
    {
        b0_sum += generic_inputs._pidgen_tracks[i] + "_L0HadronDecision_TOS == 1 || ";
    }
    b0_sum.erase(b0_sum.size() - 4, b0_sum.size() - 1);
    std::string b0_tos_only = "B0_L0HadronDecision_TOS == 1";
    std::string b0_tos_not_tis = "(B0_L0HadronDecision_TOS == 1) && "
                                 "(B0_L0Global_TIS == 0)";
    std::string b0_tis_not_tos_primary = "B0_L0Global_TIS == 1 &&"
                                         " B0_L0HadronDecision_TOS == 0";
    std::string b0_tis_only = "B0_L0Global_TIS == 1";
    std::string b0_tis_and_tos = "B0_L0Global_TIS == 1 &&"
                                 " B0_L0HadronDecision_TOS == 1";
    // std::string b0_tis_not_tos_alternative = "(B0_L0Global_TIS == 1) && "
    // "!((" + kplus_piminus + ") || (" + piplus_piminus + ") || ("
    // + kplus_kminus + "))";

    std::string tos_piplus_piminus{"p3_L0HadronDecision_TOS == 1 || "
                                   "z3_L0HadronDecision_TOS == 1"};
    std::string tos_kplus_kminus{"p1_L0HadronDecision_TOS == 1 || "
                                 "p2_L0HadronDecision_TOS == 1"};
    std::string tos_kplus_piminus{"z1_L0HadronDecision_TOS == 1 || "
                                  "z2_L0HadronDecision_TOS == 1"};

    std::string tis_piplus_piminus{"p3_L0Global_TIS == 1 || "
                                   "z3_L0Global_TIS == 1"};
    std::string tis_kplus_kminus{"p1_L0Global_TIS == 1 || "
                                 "p2_L0Global_TIS == 1"};
    std::string tis_kplus_piminus{"z1_L0Global_TIS == 1 || "
                                  "z2_L0Global_TIS == 1"};

    std::string not_tis{" && B0_L0Global_TIS == 0"};

    std::vector<std::string> filter_categories = {
        tis_piplus_piminus,
        "(" + tis_kplus_kminus + ") && !(" + tis_piplus_piminus + ")",
        "(" + tis_kplus_piminus + ") && !(" + "(" + tis_piplus_piminus + ") || (" + tis_kplus_kminus + "))",
        "( " + tos_piplus_piminus + ")" + not_tis,
        "((" + tos_kplus_kminus + ") && !(" + tos_piplus_piminus + "))" + not_tis,
        "((" + tos_kplus_piminus + ") && !(" + "(" + tos_piplus_piminus + ") || (" + tos_kplus_kminus + ")))"
            + not_tis,
        b0_tis_not_tos_primary,
        b0_tos_not_tis,
        b0_tis_only,
        b0_tos_only,
        b0_tis_and_tos,
        b0_sum
    };

    double total_mc_count = 1.0 * (*(rdf.Count()));
    std::cout << "Total MC count: " << total_mc_count << "\n";

    for (unsigned i{0}; i < filter_categories.size(); i++)
    {
        std::cout << "MC % for " << filter_categories[i] << ": "
                  << (*(rdf.Filter(filter_categories[i]).Count()) / total_mc_count) * 100 << "\n";
    }
}

void global_tis_asymmetry(input_data generic_inputs, tmva_objects tmva_info)
{
    // L0 TIS efficiency(p_T) = (N_{TIS&&!TOS}(p_T) + N_{TOS&&!TIS}(p_T)
    // / N_{TOS&&!TIS}(p_T)
    // Positive efficiency number of positive TIS in each bin / number
    // of positive TOS in each bin. Find difference between positive and
    // negative efficiencies, like with PID. MC must be filtered by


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

    // std::string selection = generate_selection(tmva_info, true, true);

    // selection += tmva_info._optimal_pidk_req + " && ";

    // selection += tmva_info._optimal_mva_req + " && ";

    // selection +=
    // // tmva_info._truth_id_selection + " && " +
    // tmva_info._b0_bkg_req + " && " + tmva_info._trigger_req + " && ";
    // selection += "B0_DTF_M_Bc > 5150 && B0_DTF_M_Bc < 5450 &&";

    std::string
        positive_tis_tos_selection = ("B0_L0Global_TIS == 1 && B0_L0HadronDecision_TOS == 1 && " + tmva_info._real_charge_branch + " > 0");
    std::string positive_tos_selection = ("B0_L0HadronDecision_TOS == 1 && " + tmva_info._real_charge_branch + " > 0");

    std::string
        negative_tis_tos_selection = ("B0_L0Global_TIS == 1 && B0_L0HadronDecision_TOS == 1 && " + tmva_info._real_charge_branch + " < 0");
    std::string negative_tos_selection = ("B0_L0HadronDecision_TOS == 1 && " + tmva_info._real_charge_branch + " < 0");

    unsigned num_years = tmva_info._specific_years.size();

    ROOT::RDF::RNode rnode_2011 = apply_mva(
        tmva_info,
        ROOT::RDataFrame(
            generic_inputs._decay_tree,
            {generic_inputs._mc_ntuple_paths[0], generic_inputs._mc_ntuple_paths[num_years]}
        )
            .Filter("true"),
        tmva_info._mva_name
    );

    ROOT::RDF::RNode rnode_2012 = apply_mva(
        tmva_info,
        ROOT::RDataFrame(
            generic_inputs._decay_tree,
            {generic_inputs._mc_ntuple_paths[1], generic_inputs._mc_ntuple_paths[1 + num_years]}
        )
            .Filter("true"),
        tmva_info._mva_name
    );

    int nbins{15};
    double min{0};
    double max{2e4};
    std::string b0_pt_variable{"B0_PT"};

    TH1D* positive_mc_weighted_tis_tos_hist_2011 = dynamic_cast<TH1D*>(
        rnode_2011.Filter(positive_tis_tos_selection)
            .Histo1D(
                {"filtered_mc_2011", "Filtered 2011 MC B Momentum", nbins, min, max},
                b0_pt_variable.c_str(),
                "gbr_weight"
            )
            ->Clone()
    );

    TH1D* positive_mc_weighted_tis_tos_hist_2012 = dynamic_cast<TH1D*>(
        rnode_2012.Filter(positive_tis_tos_selection)
            .Histo1D(
                {"filtered_mc_2012", "Filtered 2012 MC B Momentum", nbins, min, max},
                b0_pt_variable.c_str(),
                "gbr_weight"
            )
            ->Clone()
    );

    TH1D* positive_mc_weighted_tos_hist_2011 = dynamic_cast<TH1D*>(
        rnode_2011.Filter(positive_tos_selection)
            .Histo1D(
                {"filtered_mc_2011", "Filtered 2011 MC B Momentum", nbins, min, max},
                b0_pt_variable.c_str(),
                "gbr_weight"
            )
            ->Clone()
    );

    TH1D* positive_mc_weighted_tos_hist_2012 = dynamic_cast<TH1D*>(
        rnode_2012.Filter(positive_tos_selection)
            .Histo1D(
                {"filtered_mc_2012", "Filtered 2012 MC B Momentum", nbins, min, max},
                b0_pt_variable.c_str(),
                "gbr_weight"
            )
            ->Clone()
    );

    TH1D* negative_mc_weighted_tis_tos_hist_2011 = dynamic_cast<TH1D*>(
        rnode_2011.Filter(negative_tis_tos_selection)
            .Histo1D(
                {"filtered_mc_2011", "Filtered 2011 MC B Momentum", nbins, min, max},
                b0_pt_variable.c_str(),
                "gbr_weight"
            )
            ->Clone()
    );

    TH1D* negative_mc_weighted_tis_tos_hist_2012 = dynamic_cast<TH1D*>(
        rnode_2012.Filter(negative_tis_tos_selection)
            .Histo1D(
                {"filtered_mc_2012", "Filtered 2012 MC B Momentum", nbins, min, max},
                b0_pt_variable.c_str(),
                "gbr_weight"
            )
            ->Clone()
    );

    TH1D* negative_mc_weighted_tos_hist_2011 = dynamic_cast<TH1D*>(
        rnode_2011.Filter(negative_tos_selection)
            .Histo1D(
                {"filtered_mc_2011", "Filtered 2011 MC B Momentum", nbins, min, max},
                b0_pt_variable.c_str(),
                "gbr_weight"
            )
            ->Clone()
    );

    TH1D* negative_mc_weighted_tos_hist_2012 = dynamic_cast<TH1D*>(
        rnode_2012.Filter(negative_tos_selection)
            .Histo1D(
                {"filtered_mc_2012", "Filtered 2012 MC B Momentum", nbins, min, max},
                b0_pt_variable.c_str(),
                "gbr_weight"
            )
            ->Clone()
    );

    double run_one_l0_tis_asymmetry{0};
    double run_one_l0_tis_asymmetry_err{0};
    double run_one_l0_tis_asymmetry_err_numerator{0};
    double run_two_l0_tis_asymmetry{0};
    double run_two_l0_tis_asymmetry_err{0};
    double run_two_l0_tis_asymmetry_err_numerator{0};

    int run_one_bin_count{0};
    double run_one_bin_count_err{0};
    int run_two_bin_count{0};
    double run_two_bin_count_err{0};

    for (int i{1}; i < nbins + 1; i++)
    {
        std::cout << "\nPrints for bin " << i << "...\n";
        int positive_2011_ntis_and_tos = positive_mc_weighted_tis_tos_hist_2011->GetBinContent(i);
        int positive_2011_ntos = positive_mc_weighted_tos_hist_2011->GetBinContent(i);

        int positive_2012_ntis_and_tos = positive_mc_weighted_tis_tos_hist_2012->GetBinContent(i);
        int positive_2012_ntos = positive_mc_weighted_tos_hist_2012->GetBinContent(i);

        int negative_2011_ntis_and_tos = negative_mc_weighted_tis_tos_hist_2011->GetBinContent(i);
        int negative_2011_ntos = negative_mc_weighted_tos_hist_2011->GetBinContent(i);

        int negative_2012_ntis_and_tos = negative_mc_weighted_tis_tos_hist_2012->GetBinContent(i);
        int negative_2012_ntos = negative_mc_weighted_tos_hist_2012->GetBinContent(i);

        int positive_2011_ntis_and_tos_err = positive_mc_weighted_tis_tos_hist_2011->GetBinError(i);
        int positive_2011_ntos_err = positive_mc_weighted_tos_hist_2011->GetBinError(i);

        int positive_2012_ntis_and_tos_err = positive_mc_weighted_tis_tos_hist_2012->GetBinError(i);
        int positive_2012_ntos_err = positive_mc_weighted_tos_hist_2012->GetBinError(i);

        int negative_2011_ntis_and_tos_err = negative_mc_weighted_tis_tos_hist_2011->GetBinError(i);
        int negative_2011_ntos_err = negative_mc_weighted_tos_hist_2011->GetBinError(i);

        int negative_2012_ntis_and_tos_err = negative_mc_weighted_tis_tos_hist_2012->GetBinError(i);
        int negative_2012_ntos_err = negative_mc_weighted_tos_hist_2012->GetBinError(i);

        // std::cout << "Bin number, 2011 ntis_and_tos, positive 2011 "
        // "ntis_and_tos, positive "
        // "2011 ntos:" << i << ", " << positive_2011_ntis_and_tos << " +/- "
        // << positive_2011_ntis_and_tos_err << ", " << positive_2011_ntos
        // << " +/- "
        // << positive_2011_ntos_err << "\n";

        // std::cout << "Bin number, 2012 ntis_and_tos, positive 2012 "
        // "ntis_and_tos, positive "
        // "2012 ntos:" << i << ", " << positive_2012_ntis_and_tos << " +/- "
        // << positive_2012_ntis_and_tos_err << ", " << positive_2012_ntos
        // << " +/- "
        // << positive_2012_ntos_err << "\n";

        // std::cout << "Bin number, 2011 ntis_and_tos, negative 2011 "
        // "ntis_and_tos, negative "
        // "2011 ntos:" << i << ", " << negative_2011_ntis_and_tos << " +/- "
        // << negative_2011_ntis_and_tos_err << ", " << negative_2011_ntos
        // << " +/- "
        // << negative_2011_ntos_err << "\n";

        // std::cout << "Bin number, 2012 ntis_and_tos, negative 2012 "
        // "ntis_and_tos, negative "
        // "2012 ntos:" << i << ", " << negative_2012_ntis_and_tos << " +/- "
        // << negative_2012_ntis_and_tos_err << ", " << negative_2012_ntos
        // << " +/- "
        // << negative_2012_ntos_err << "\n";

        bool non_empty_2011_positive = positive_2011_ntis_and_tos > 0 && positive_2011_ntos > 0;
        bool non_empty_2011_negative = negative_2011_ntis_and_tos > 0 && negative_2011_ntos > 0;

        bool non_empty_2012_positive = positive_2012_ntis_and_tos > 0 && positive_2012_ntos > 0;
        bool non_empty_2012_negative = negative_2012_ntis_and_tos > 0 && negative_2012_ntos > 0;

        // Atis
        if (non_empty_2011_positive && non_empty_2011_negative)
        {
            // N_TIS over NTOS
            double positive_2011_efficiency = (1.0 * positive_2011_ntis_and_tos) / positive_2011_ntos;

            // z = x / y error propagation
            double positive_2011_efficiency_err = positive_2011_efficiency
                                                  * std::sqrt(
                                                      std::pow(
                                                          (1.0 * positive_2011_ntis_and_tos_err
                                                           / positive_2011_ntis_and_tos),
                                                          2
                                                      )
                                                      + std::pow(
                                                          (1.0 * positive_2011_ntos_err / positive_2011_ntos),
                                                          2
                                                      )
                                                  );

            double negative_2011_efficiency = (1.0 * negative_2011_ntis_and_tos) / negative_2011_ntos;

            double negative_2011_efficiency_err = negative_2011_efficiency
                                                  * std::sqrt(
                                                      std::pow(
                                                          (1.0 * negative_2011_ntis_and_tos_err
                                                           / negative_2011_ntis_and_tos),
                                                          2
                                                      )
                                                      + std::pow(
                                                          (1.0 * negative_2011_ntos_err / negative_2011_ntos),
                                                          2
                                                      )
                                                  );


            // Number of bin entries
            int current_run_one_bin_count = positive_2011_ntos + negative_2011_ntos;
            double current_run_one_bin_count_err = std::sqrt(
                std::pow(positive_2011_ntos_err, 2) + std::pow(negative_2011_ntos_err, 2)
            );

            std::cout << "Current bin run one positive + negative TOS "
                         "entries "
                      << current_run_one_bin_count << " +/- " << current_run_one_bin_count_err << "\n";

            std::cout << "Current bin run one positive efficiencies "
                         "and errors: "
                      << positive_2011_efficiency << " +/- " << positive_2011_efficiency_err << "\n";

            std::cout << "Current bin run one negative efficiencies "
                         "and errors: "
                      << negative_2011_efficiency << " +/- " << negative_2011_efficiency_err << "\n";

            // Summing for later (N)
            run_one_bin_count += current_run_one_bin_count;
            run_one_bin_count_err += std::pow(current_run_one_bin_count_err, 2);

            double run_one_asymmetry_numerator = negative_2011_efficiency - positive_2011_efficiency;
            double run_one_asymmetry_denominator = negative_2011_efficiency + positive_2011_efficiency;

            double unweighted_current_run_one_l0_tis_asymmetry = run_one_asymmetry_numerator
                                                                 / run_one_asymmetry_denominator;


            // Weighting by number of bins (integration)
            run_one_l0_tis_asymmetry += current_run_one_bin_count * unweighted_current_run_one_l0_tis_asymmetry;

            // Error for z = x +/- y (numerator and denominator of
            // asymmetry fraction)
            double run_one_tis_asymmetry_err_factor = std::sqrt(
                (negative_2011_efficiency_err * negative_2011_efficiency_err)
                + (positive_2011_efficiency_err * positive_2011_efficiency_err)
            );

            // Error for z = x / y (asymmetry fraction)
            double unweighted_current_run_one_l0_tis_asymmetry_err = fabs(
                unweighted_current_run_one_l0_tis_asymmetry
                * std::sqrt(
                    std::pow((run_one_tis_asymmetry_err_factor / run_one_asymmetry_numerator), 2)
                    + std::pow((run_one_tis_asymmetry_err_factor / run_one_asymmetry_denominator), 2)
                )
            );

            run_one_l0_tis_asymmetry_err_numerator = std::pow(
                current_run_one_bin_count * unweighted_current_run_one_l0_tis_asymmetry_err,
                2
            );

            std::cout << "Current bin run one tis asymmetry: " << unweighted_current_run_one_l0_tis_asymmetry
                      << " +/- " << unweighted_current_run_one_l0_tis_asymmetry_err << "\n";

            if (!(unweighted_current_run_one_l0_tis_asymmetry == 0.0))
            {
                // Error for z = x * y (weighting * asymmetry fraction)
                // run_one_l0_tis_asymmetry_err +=
                // std::pow((current_run_one_bin_count
                // * unweighted_current_run_one_l0_tis_asymmetry) *
                // std::sqrt(
                // std::pow(current_run_one_bin_count_err
                // / (1.0 * current_run_one_bin_count), 2) +
                // std::pow(unweighted_current_run_one_l0_tis_asymmetry_err
                // / unweighted_current_run_one_l0_tis_asymmetry, 2)), 2);
                // std::pow(current_run_one_bin_count
                // * unweighted_current_run_one_l0_tis_asymmetry_err, 2);
                // std::pow(unweighted_current_run_one_l0_tis_asymmetry_err, 2);
            }
        }

        // Same as above but for 2012
        if (non_empty_2012_positive && non_empty_2012_negative)
        {
            double positive_2012_efficiency = (1.0 * positive_2012_ntis_and_tos) / positive_2012_ntos;

            double positive_2012_efficiency_err = positive_2012_efficiency
                                                  * std::sqrt(
                                                      std::pow(
                                                          (1.0 * positive_2012_ntis_and_tos_err
                                                           / positive_2012_ntis_and_tos),
                                                          2
                                                      )
                                                      + std::pow(
                                                          (1.0 * positive_2012_ntos_err / positive_2012_ntos),
                                                          2
                                                      )
                                                  );

            double negative_2012_efficiency = (1.0 * negative_2012_ntis_and_tos) / negative_2012_ntos;

            double negative_2012_efficiency_err = negative_2012_efficiency
                                                  * std::sqrt(
                                                      std::pow(
                                                          (1.0 * negative_2012_ntis_and_tos_err
                                                           / negative_2012_ntis_and_tos),
                                                          2
                                                      )
                                                      + std::pow(
                                                          (1.0 * negative_2012_ntos_err / negative_2012_ntos),
                                                          2
                                                      )
                                                  );

            int current_run_two_bin_count = positive_2012_ntos + negative_2012_ntos;
            double current_run_two_bin_count_err = std::sqrt(
                std::pow(positive_2012_ntos_err, 2) + std::pow(negative_2012_ntos_err, 2)
            );

            std::cout << "Current bin run two positive + negative TOS "
                         "entries "
                      << current_run_two_bin_count << " +/- " << current_run_two_bin_count_err << "\n";

            std::cout << "Current bin positive run two efficiencies and "
                         "errors: "
                      << positive_2012_efficiency << " +/- " << positive_2012_efficiency_err << "\n";

            std::cout << "Current bin negative run two efficiencies and "
                         "errors: "
                      << negative_2012_efficiency << " +/- " << negative_2012_efficiency_err << "\n";


            run_two_bin_count += current_run_two_bin_count;
            run_two_bin_count_err += std::pow(current_run_two_bin_count_err, 2);

            double run_two_asymmetry_numerator = negative_2012_efficiency - positive_2012_efficiency;
            double run_two_asymmetry_denominator = negative_2012_efficiency + positive_2012_efficiency;
            double unweighted_current_run_two_l0_tis_asymmetry = run_two_asymmetry_numerator
                                                                 / run_two_asymmetry_denominator;

            run_two_l0_tis_asymmetry += current_run_two_bin_count * unweighted_current_run_two_l0_tis_asymmetry;


            // Error for z = x +/- y
            double run_two_tis_asymmetry_err_factor = std::sqrt(
                (negative_2012_efficiency_err * negative_2012_efficiency_err)
                + (positive_2012_efficiency_err * positive_2012_efficiency_err)
            );

            // Error for z = x/y
            double unweighted_current_run_two_l0_tis_asymmetry_err = fabs(
                unweighted_current_run_two_l0_tis_asymmetry
                * std::sqrt(
                    std::pow((run_two_tis_asymmetry_err_factor / run_two_asymmetry_numerator), 2)
                    + std::pow((run_two_tis_asymmetry_err_factor / run_two_asymmetry_denominator), 2)
                )
            );

            run_two_l0_tis_asymmetry_err_numerator = std::pow(
                current_run_two_bin_count * unweighted_current_run_two_l0_tis_asymmetry_err,
                2
            );

            std::cout << "Current bin run two tis asymmetry: " << unweighted_current_run_two_l0_tis_asymmetry
                      << " +/- " << unweighted_current_run_two_l0_tis_asymmetry_err << "\n";

            if (!(unweighted_current_run_two_l0_tis_asymmetry == 0.0))
            {
                // Error for z = x * y (final)
                // run_two_l0_tis_asymmetry_err +=
                // std::pow((current_run_two_bin_count
                // * unweighted_current_run_two_l0_tis_asymmetry) *
                // std::sqrt(
                // std::pow(current_run_two_bin_count_err
                // / (1.0 * current_run_two_bin_count), 2) +
                // std::pow(unweighted_current_run_two_l0_tis_asymmetry_err
                // / unweighted_current_run_two_l0_tis_asymmetry, 2)), 2);
                // std::pow(current_run_two_bin_count
                // * unweighted_current_run_two_l0_tis_asymmetry_err, 2);
                // std::pow(unweighted_current_run_two_l0_tis_asymmetry_err, 2);
            }
        }
    }

    // (Sum over bins of n_i*A_i) / N, where n_i is the entries in the ith
    // bin, A_i is the L0 global tis asymmetry in that bin and N is the total
    // number of bin entries. All of these terms have errors...
    // double run_one_l0_tis_asymmetry_sum = run_one_l0_tis_asymmetry;
    run_one_l0_tis_asymmetry /= (1.0 * run_one_bin_count);
    run_one_bin_count_err = std::sqrt(run_one_bin_count_err);

    // double run_one_asymmetry_sum_error =
    // std::sqrt(run_one_l0_tis_asymmetry_err);
    // / (1.0 * run_one_bin_count);
    // std::sqrt(1.0 / run_one_bin_count);

    // z = x / y propagation, where delta x is the uncertainty on the sum of
    // the bin-entry-weighted asymmetries, delta y is the uncertainty on
    // the sum of the bin
    // entries and z is the averaged L0 global TIS asymmetry
    run_one_l0_tis_asymmetry_err = std::sqrt(
        run_one_l0_tis_asymmetry_err_numerator / std::pow(run_one_bin_count, 2)
    );

    // double run_two_l0_tis_asymmetry_sum = run_two_l0_tis_asymmetry;
    run_two_l0_tis_asymmetry /= (1.0 * run_two_bin_count);
    run_two_bin_count_err = std::sqrt(run_two_bin_count_err);

    // double run_two_asymmetry_sum_error =
    // std::sqrt(run_two_l0_tis_asymmetry_err);
    /// / (1.0 * run_two_bin_count);

    run_two_l0_tis_asymmetry_err = std::sqrt(
        run_two_l0_tis_asymmetry_err_numerator / std::pow(run_two_bin_count, 2)
    );

    // L0 asymmetry is w1 * A_L0_TIS + w2 * A_L0_TOS/(w1 + w2).
    // w1 is 0.64 since 64% events pass TIS
    // w2 is 0.36 since 36% events pass TOS&&!TIS, therefore w1/(w1 + w2) = 0.64
    double tis_weighting{0.64};
    run_one_l0_tis_asymmetry *= tis_weighting;
    run_one_l0_tis_asymmetry_err *= tis_weighting;
    run_two_l0_tis_asymmetry *= tis_weighting;
    run_two_l0_tis_asymmetry_err *= tis_weighting;

    std::cout << "Run I total valid bin entries: " << run_one_bin_count << " +/- " << run_one_bin_count_err
              << "\n";
    std::cout << "Run II total valid bin entries: " << run_two_bin_count << " +/- " << run_two_bin_count_err
              << "\n";

    std::cout << "Run I L0 Global TIS asymmetry correction: " << run_one_l0_tis_asymmetry << " +/- "
              << run_one_l0_tis_asymmetry_err << "\n";

    std::cout << "Run II L0 Global TIS asymmetry correction: " << run_two_l0_tis_asymmetry << " +/- "
              << run_two_l0_tis_asymmetry_err << "\n";

    double run_one_luminosity = 3.0;
    double run_two_luminosity = 5.7;

    double total_l0_tis_asymmetry = (run_one_luminosity * run_one_l0_tis_asymmetry
                                     + run_two_luminosity * run_two_l0_tis_asymmetry)
                                    / (run_one_luminosity + run_two_luminosity);
    double total_l0_tis_asymmetry_err = std::sqrt(
        (std::pow(run_one_luminosity * run_one_l0_tis_asymmetry_err, 2)
         + std::pow(run_two_luminosity * run_two_l0_tis_asymmetry_err, 2))
        / std::pow((run_one_luminosity + run_two_luminosity), 2)
    );

    std::cout << "Combined L0 Global TIS asymmetry correction: " << total_l0_tis_asymmetry << " +/- "
              << total_l0_tis_asymmetry_err << "\n";
}

std::vector<double>
global_tos_asymmetry_per_pair(input_data generic_inputs, tmva_objects tmva_info, int meson_pair_index)
{
    // Using the efficiency tables to fold over E_T for the specified
    // kaon and pion tracks to produce value for L0 asymmetry.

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
    int num_years = round(tmva_info._specific_years.size());

    int nbins{100};
    double min{0};
    double max{2e4};
    std::vector<std::string> mu_md = {"MU", "MD"};
    // Positive Ds daughter pion means negative Dm kaon and positive first Dm
    // pion
    std::vector<std::string> inner_outer = {"inner", "outer"};

    std::vector<std::vector<std::string>> et_variables = {
        {"z3_PE", "p3_PE"},
        {"p2_PE", "p1_PE"},
        {"z1_PE", "z2_PE"}
    };
    // Positive means the charge of the Ds pion in positive
    std::vector<std::vector<std::string>> positive_mesons = {
        {"piplus", "piminus"},
        {"Kplus", "Kminus"},
        {"Kplus", "piminus"}
    };
    std::vector<std::vector<std::string>> negative_mesons = {
        {"piminus", "piplus"},
        {"Kminus", "Kplus"},
        {"Kminus", "piplus"}
    };

    std::string piplus_piminus{"p3_L0HadronDecision_TOS == 1 || "
                               "z3_L0HadronDecision_TOS == 1"};
    std::string kplus_kminus{"p1_L0HadronDecision_TOS == 1 || "
                             "p2_L0HadronDecision_TOS == 1"};
    std::string kplus_piminus{"z1_L0HadronDecision_TOS == 1 || "
                              "z2_L0HadronDecision_TOS == 1"};

    std::vector<std::string> tos_requirements = {
        piplus_piminus,
        "(" + kplus_kminus + ") && !(" + piplus_piminus + ")",
        "(" + kplus_piminus + ") && !(" + "(" + piplus_piminus + ") || (" + kplus_kminus + "))"
    };


    double_vectors inner_outer_first_meson_asymmetries(
        2,
        std::vector<double>(num_years * tmva_info._specific_polarities.size(), 0)
    );
    std::vector<std::vector<int>> inner_outer_first_meson_bin_counts(
        2,
        std::vector<int>(num_years * tmva_info._specific_polarities.size(), 0)
    );

    double_vectors inner_outer_first_meson_asymmetry_errs(
        2,
        std::vector<double>(num_years * tmva_info._specific_polarities.size(), 0)
    );
    std::vector<std::vector<int>> inner_outer_first_meson_bin_count_errs(
        2,
        std::vector<int>(num_years * tmva_info._specific_polarities.size(), 0)
    );

    double_vectors inner_outer_second_meson_asymmetries(
        2,
        std::vector<double>(num_years * tmva_info._specific_polarities.size(), 0)
    );
    std::vector<std::vector<int>> inner_outer_second_meson_bin_counts(
        2,
        std::vector<int>(num_years * tmva_info._specific_polarities.size(), 0)
    );

    double_vectors inner_outer_second_meson_asymmetry_errs(
        2,
        std::vector<double>(num_years * tmva_info._specific_polarities.size(), 0)
    );
    std::vector<std::vector<int>> inner_outer_second_meson_bin_count_errs(
        2,
        std::vector<int>(num_years * tmva_info._specific_polarities.size(), 0)
    );

    std::vector<double_vectors> inner_outer_first_second_asymmetries = {
        inner_outer_first_meson_asymmetries,
        inner_outer_second_meson_asymmetries
    };
    std::vector<double_vectors> inner_outer_first_second_asymmetry_errs = {
        inner_outer_first_meson_asymmetry_errs,
        inner_outer_second_meson_asymmetry_errs
    };

    std::vector<std::vector<std::vector<int>>> inner_outer_first_second_bin_counts = {
        inner_outer_first_meson_bin_counts,
        inner_outer_second_meson_bin_counts
    };
    std::vector<std::vector<std::vector<int>>> inner_outer_first_second_bin_count_errs = {
        inner_outer_first_meson_bin_count_errs,
        inner_outer_second_meson_bin_count_errs
    };

    std::string efficiency_file_dir = generic_inputs._lzero_efficiency_dir;

    for (unsigned i{0}; i < tmva_info._specific_years.size(); i++)
    {
        for (unsigned j{0}; j < tmva_info._specific_polarities.size(); j++)
        {
            int year_polarity_index = i + (num_years * j);
            for (unsigned k{0}; k < positive_mesons[0].size(); k++)
            {
                for (unsigned l{0}; l < inner_outer.size(); l++)
                {
                    std::cout << "Reading " << generic_inputs._mc_ntuple_paths[year_polarity_index] << "\n";

                    ROOT::RDF::RNode rnode = ROOT::RDataFrame(
                        generic_inputs._decay_tree,
                        generic_inputs._mc_ntuple_paths[year_polarity_index]
                    );

                    TH1D* et_hist = dynamic_cast<TH1D*>(
                        rnode.Filter(tos_requirements[meson_pair_index])
                            .Histo1D(
                                {("et_hist" + tmva_info._specific_years[i] + "_"
                                  + tmva_info._specific_polarities[j] + "_"
                                  + positive_mesons[meson_pair_index][k] + "_" + inner_outer[l])
                                     .c_str(),
                                 ("Transverse energy for " + tmva_info._specific_years[i] + " "
                                  + tmva_info._specific_polarities[j] + " "
                                  + positive_mesons[meson_pair_index][k] + " " + inner_outer[l])
                                     .c_str(),
                                 nbins,
                                 min,
                                 max},
                                et_variables[meson_pair_index][k].c_str(),
                                "gbr_weight"
                            )
                            ->Clone()
                    );

                    int n{0};

                    // No 2015 files exist
                    std::string year = tmva_info._specific_years[i];
                    year = year.compare("2015") == 0 ? "2016" : year;

                    std::string positive_eff_file_name = efficiency_file_dir + "eff_" + inner_outer[l] + "_"
                                                         + positive_mesons[meson_pair_index][k] + "_" + year
                                                         + "_" + mu_md[j] + ".txt";

                    std::string positive_eff_err_file_name = efficiency_file_dir + "eff_" + inner_outer[l]
                                                             + "_" + positive_mesons[meson_pair_index][k]
                                                             + "_" + year + "_" + mu_md[j] + "_err.txt";

                    std::cout << "\n\nCalculating efficiencies for " << et_hist->GetTitle() << "\n\n";
                    std::cout << "Reading " << positive_eff_file_name << "\n";

                    if (gSystem->AccessPathName(positive_eff_file_name.c_str()))
                    {
                        std::cout << "Could not find file. Exiting...\n";
                        exit(0);
                    }


                    FILE* positive_eff_file = fopen(positive_eff_file_name.c_str(), "r");
                    FILE* positive_eff_err_file = fopen(positive_eff_err_file_name.c_str(), "r");

                    n = 0;
                    double positive_effs[100];
                    while (!feof(positive_eff_file))
                    {
                        if (fscanf(positive_eff_file, "%lf", &positive_effs[n]) != 1)
                        {
                            continue;
                        }
                        n++;
                    }

                    n = 0;
                    double positive_eff_errs[100];
                    while (!feof(positive_eff_err_file))
                    {
                        if (fscanf(positive_eff_err_file, "%lf", &positive_eff_errs[n]) != 1)
                        {
                            continue;
                        }
                        n++;
                    }

                    std::string negative_eff_file_name = efficiency_file_dir + "eff_" + inner_outer[l] + "_"
                                                         + negative_mesons[meson_pair_index][k] + "_" + year
                                                         + "_" + mu_md[j] + ".txt";

                    std::string negative_eff_err_file_name = efficiency_file_dir + "eff_" + inner_outer[l]
                                                             + "_" + negative_mesons[meson_pair_index][k]
                                                             + "_" + year + "_" + mu_md[j] + "_err.txt";

                    FILE* negative_eff_file = fopen(negative_eff_file_name.c_str(), "r");
                    FILE* negative_eff_err_file = fopen(negative_eff_err_file_name.c_str(), "r");


                    n = 0;
                    double negative_effs[100];
                    while (!feof(negative_eff_file))
                    {
                        if (fscanf(negative_eff_file, "%lf", &negative_effs[n]) != 1)
                        {
                            continue;
                        }
                        n++;
                    }

                    n = 0;
                    double negative_eff_errs[100];
                    while (!feof(negative_eff_err_file))
                    {
                        if (fscanf(negative_eff_err_file, "%lf", &negative_eff_errs[n]) != 1)
                        {
                            continue;
                        }
                        n++;
                    }

                    // Sum w_i^2 x_i^2
                    double first_second_tos_asymmetry_numerator{0};

                    for (int m{1}; m < nbins + 1; m++)
                    {
                        int num_entries = et_hist->GetBinContent(m);
                        int num_entries_err = et_hist->GetBinError(m);

                        bool non_empty = num_entries > 0;
                        if (!non_empty)
                        {
                            num_entries_err = 0.0;
                        }

                        double positive_efficiency = positive_effs[m - 1];
                        double positive_efficiency_err = positive_eff_errs[m - 1];

                        double negative_efficiency = negative_effs[m - 1];
                        double negative_efficiency_err = negative_eff_errs[m - 1];


                        inner_outer_first_second_bin_counts[k][l][year_polarity_index] += num_entries;
                        inner_outer_first_second_bin_count_errs[k][l][year_polarity_index] += num_entries_err;

                        if (non_empty)
                        {
                            double asymmetry_numerator = negative_efficiency - positive_efficiency;
                            double asymmetry_denominator = negative_efficiency + positive_efficiency;

                            double unweighted_current_l0_tos_asymmetry = asymmetry_numerator
                                                                         / asymmetry_denominator;

                            double tos_asymmetry_err_factor{0.0};
                            double unweighted_current_l0_tos_asymmetry_err{0.0};
                            if (unweighted_current_l0_tos_asymmetry != 0.0)
                            {
                                tos_asymmetry_err_factor = std::sqrt(
                                    (negative_efficiency_err * negative_efficiency_err)
                                    + (positive_efficiency_err * positive_efficiency_err)
                                );

                                unweighted_current_l0_tos_asymmetry_err = fabs(
                                    unweighted_current_l0_tos_asymmetry
                                    * std::sqrt(
                                        std::pow((tos_asymmetry_err_factor / asymmetry_numerator), 2)
                                        + std::pow((tos_asymmetry_err_factor / asymmetry_denominator), 2)
                                    )
                                );
                            }

                            inner_outer_first_second_asymmetries[k][l][year_polarity_index] += num_entries
                                                                                               * unweighted_current_l0_tos_asymmetry;

                            first_second_tos_asymmetry_numerator += std::pow(
                                num_entries * unweighted_current_l0_tos_asymmetry_err,
                                2
                            );

                            std::cout << "Current bin tos asymmetry: " << unweighted_current_l0_tos_asymmetry
                                      << " +/- " << unweighted_current_l0_tos_asymmetry_err << "\n";
                        }
                    }

                    inner_outer_first_second_asymmetries
                        [k][l]
                        [year_polarity_index] /= (1.0 * inner_outer_first_second_bin_counts[k][l][year_polarity_index]);
                    inner_outer_first_second_bin_count_errs[k][l][year_polarity_index] = std::sqrt(
                        inner_outer_first_second_bin_count_errs[k][l][year_polarity_index]
                    );

                    inner_outer_first_second_asymmetry_errs[k][l][year_polarity_index] = std::sqrt(
                        first_second_tos_asymmetry_numerator
                        / std::pow(inner_outer_first_second_bin_counts[k][l][year_polarity_index], 2)
                    );

                    // std::sqrt(fabs(((first_second_tos_asymmetry_numerator
                    // / inner_outer_first_second_bin_counts[k][l][year_polarity_index])
                    // - inner_outer_first_second_asymmetries[k][l][year_polarity_index]) *
                    // (kaon_pion_tos_asymmetry_err_term_two / ((std::pow(
                    // inner_outer_first_second_bin_counts[k][l][year_polarity_index], 2)
                    // - kaon_pion_tos_asymmetry_err_term_two)))));

                    std::cout << "Total valid bin entries: "
                              << inner_outer_first_second_bin_counts[k][l][year_polarity_index] << " +/- "
                              << inner_outer_first_second_bin_count_errs[k][l][year_polarity_index] << "\n";

                    std::cout << "L0 Hadron TOS asymmetry correction for " << et_hist->GetTitle() << ": "
                              << inner_outer_first_second_asymmetries[k][l][year_polarity_index] << " +/- "
                              << inner_outer_first_second_asymmetry_errs[k][l][year_polarity_index] << "\n";
                }
            }
        }
    }

    // Average for year and polarity using luminosity weightings for
    // each meson, inner/outer. Then do kaon plus pion asymmetry

    std::map<std::string, double> luminosities = generic_inputs._luminosities;

    double run_one_weighting_total{0};
    double run_one_first_second_inner_tos_asymmetry{0};
    double run_one_first_second_inner_tos_asymmetry_err{0};
    double run_one_first_second_outer_tos_asymmetry{0};
    double run_one_first_second_outer_tos_asymmetry_err{0};

    double run_two_weighting_total{0};
    double run_two_first_second_inner_tos_asymmetry{0};
    double run_two_first_second_inner_tos_asymmetry_err{0};
    double run_two_first_second_outer_tos_asymmetry{0};
    double run_two_first_second_outer_tos_asymmetry_err{0};

    double weighting_total{0};
    double first_second_inner_tos_asymmetry{0};
    double first_second_inner_tos_asymmetry_err{0};
    double first_second_outer_tos_asymmetry{0};
    double first_second_outer_tos_asymmetry_err{0};

    // Error method from
    // https://seismo.berkeley.edu/~kirchner/Toolkits/Toolkit_12.pdf
    // Bevington, P. R., Data Reduction and Error Analysis for the Physical
    // Sciences, 336 pp., McGraw-Hill, 1969.

    // Sum w_i x_i^2
    // double kaon_pion_inner_tos_asymmetry_err_numerator{0};
    // Sum w_i^2
    // double kaon_pion_inner_tos_asymmetry_err_term_two{0};

    // double kaon_pion_outer_tos_asymmetry_err_numerator{0};
    // double kaon_pion_outer_tos_asymmetry_err_term_two{0};

    // Sum w_i^ x_i^2
    double run_one_first_second_inner_tos_asymmetry_err_numerator{0};
    double run_two_first_second_inner_tos_asymmetry_err_numerator{0};
    double first_second_inner_tos_asymmetry_err_numerator{0};

    double run_one_first_second_outer_tos_asymmetry_err_numerator{0};
    double run_two_first_second_outer_tos_asymmetry_err_numerator{0};
    double first_second_outer_tos_asymmetry_err_numerator{0};

    for (unsigned i{0}; i < tmva_info._specific_years.size(); i++)
    {
        for (unsigned j{0}; j < tmva_info._specific_polarities.size(); j++)
        {
            int year_polarity_index = i + (num_years * j);
            double weighting = luminosities[tmva_info._specific_years[i]];
            weighting_total += weighting;

            double unweighted_first_second_inner_tos_asymmetry = inner_outer_first_second_asymmetries[0][0][year_polarity_index]
                                                                 + inner_outer_first_second_asymmetries
                                                                     [1][0][year_polarity_index];
            double current_first_second_inner_tos_asymmetry = weighting
                                                              * unweighted_first_second_inner_tos_asymmetry;

            double current_first_second_inner_tos_asymmetry_err = std::sqrt(
                std::pow(inner_outer_first_second_asymmetry_errs[0][0][year_polarity_index], 2)
                + std::pow(inner_outer_first_second_asymmetry_errs[1][0][year_polarity_index], 2)
            );

            first_second_inner_tos_asymmetry_err_numerator += std::pow(
                weighting * current_first_second_inner_tos_asymmetry_err,
                2
            );

            double unweighted_current_first_second_outer_tos_asymmetry = inner_outer_first_second_asymmetries
                                                                             [0][1][year_polarity_index]
                                                                         + inner_outer_first_second_asymmetries
                                                                             [1][1][year_polarity_index];

            double current_first_second_outer_tos_asymmetry = weighting
                                                              * unweighted_current_first_second_outer_tos_asymmetry;

            double current_first_second_outer_tos_asymmetry_err = std::sqrt(
                std::pow(inner_outer_first_second_asymmetry_errs[0][1][year_polarity_index], 2)
                + std::pow(inner_outer_first_second_asymmetry_errs[1][1][year_polarity_index], 2)
            );

            first_second_outer_tos_asymmetry_err_numerator += std::pow(
                weighting * current_first_second_outer_tos_asymmetry_err,
                2
            );

            first_second_inner_tos_asymmetry += current_first_second_inner_tos_asymmetry;
            first_second_outer_tos_asymmetry += current_first_second_outer_tos_asymmetry;

            std::string year = tmva_info._specific_years[i];
            if (year.compare("2011") == 0 || year.compare("2012") == 0)
            {
                run_one_weighting_total += weighting;
                run_one_first_second_inner_tos_asymmetry_err_numerator += std::pow(
                    weighting * current_first_second_inner_tos_asymmetry_err,
                    2
                );
                run_one_first_second_outer_tos_asymmetry_err_numerator += std::pow(
                    weighting * current_first_second_outer_tos_asymmetry_err,
                    2
                );

                run_one_first_second_inner_tos_asymmetry += current_first_second_inner_tos_asymmetry;
                run_one_first_second_outer_tos_asymmetry += current_first_second_outer_tos_asymmetry;
            }
            else
            {
                run_two_weighting_total += weighting;
                run_two_first_second_inner_tos_asymmetry_err_numerator += std::pow(
                    weighting * current_first_second_inner_tos_asymmetry_err,
                    2
                );
                run_two_first_second_outer_tos_asymmetry_err_numerator += std::pow(
                    weighting * current_first_second_outer_tos_asymmetry_err,
                    2
                );

                run_two_first_second_inner_tos_asymmetry += current_first_second_inner_tos_asymmetry;
                run_two_first_second_outer_tos_asymmetry += current_first_second_outer_tos_asymmetry;
            }
        }
    }

    run_one_first_second_inner_tos_asymmetry /= run_one_weighting_total;
    run_one_first_second_inner_tos_asymmetry_err = std::sqrt(
        run_one_first_second_inner_tos_asymmetry_err_numerator / std::pow(run_one_weighting_total, 2)
    );

    run_two_first_second_inner_tos_asymmetry /= run_two_weighting_total;
    run_two_first_second_inner_tos_asymmetry_err = std::sqrt(
        run_two_first_second_inner_tos_asymmetry_err_numerator / std::pow(run_two_weighting_total, 2)
    );

    first_second_inner_tos_asymmetry /= weighting_total;
    first_second_inner_tos_asymmetry_err = std::sqrt(
        first_second_inner_tos_asymmetry_err_numerator / std::pow(weighting_total, 2)
    );
    // tos_weighting * std::sqrt(fabs(((kaon_pion_inner_tos_asymmetry_err_numerator
    // / weighting_total) - kaon_pion_inner_tos_asymmetry) *
    // (kaon_pion_inner_tos_asymmetry_err_term_two / ((std::pow(weighting_total, 2)
    // - kaon_pion_inner_tos_asymmetry_err_term_two)))));

    run_one_first_second_outer_tos_asymmetry /= run_one_weighting_total;
    run_one_first_second_outer_tos_asymmetry_err = std::sqrt(
        run_one_first_second_outer_tos_asymmetry_err_numerator / std::pow(run_one_weighting_total, 2)
    );

    run_two_first_second_outer_tos_asymmetry /= run_two_weighting_total;
    run_two_first_second_outer_tos_asymmetry_err = std::sqrt(
        run_two_first_second_outer_tos_asymmetry_err_numerator / std::pow(run_two_weighting_total, 2)
    );

    first_second_outer_tos_asymmetry /= weighting_total;
    first_second_outer_tos_asymmetry_err = std::sqrt(
        first_second_outer_tos_asymmetry_err_numerator / std::pow(weighting_total, 2)
    );
    // tos_weighting * std::sqrt(((kaon_pion_outer_tos_asymmetry_err_numerator
    // / weighting_total) - kaon_pion_outer_tos_asymmetry) *
    // (kaon_pion_outer_tos_asymmetry_err_term_two / ((std::pow(weighting_total, 2)
    // - kaon_pion_outer_tos_asymmetry_err_term_two))));

    std::vector<std::string> pair = {"PiPi", "KK", "KPi"};

    std::cout << pair[meson_pair_index]
              << " Inner L0 Hadron TOS asymmetry: " << first_second_inner_tos_asymmetry << " \\pm "
              << first_second_inner_tos_asymmetry_err << "\n";

    std::cout << pair[meson_pair_index]
              << " Outer L0 Hadron TOS asymmetry: " << first_second_outer_tos_asymmetry << " \\pm "
              << first_second_outer_tos_asymmetry_err << "\n";

    if (first_second_inner_tos_asymmetry_err > first_second_outer_tos_asymmetry_err)
    {
        std::cout << "Using inner HCAL asymmetry...\n";
        return {
            run_one_first_second_inner_tos_asymmetry,
            run_one_first_second_inner_tos_asymmetry_err,
            run_two_first_second_inner_tos_asymmetry,
            run_two_first_second_inner_tos_asymmetry_err,
            first_second_inner_tos_asymmetry,
            first_second_inner_tos_asymmetry_err
        };
    }
    else
    {
        std::cout << "Using outer HCAL asymmetry...\n";
        return {
            run_one_first_second_outer_tos_asymmetry,
            run_one_first_second_outer_tos_asymmetry_err,
            run_two_first_second_outer_tos_asymmetry,
            run_two_first_second_outer_tos_asymmetry_err,
            first_second_outer_tos_asymmetry,
            first_second_outer_tos_asymmetry_err
        };
    }
}

void global_tos_asymmetry(input_data generic_inputs, tmva_objects tmva_info)
{
    // Calculate the total TOS asymmetry for 3 meson pairs

    double run_one_l0_tos_asymmetry{0};
    double run_one_l0_tos_asymmetry_err{0};

    double run_two_l0_tos_asymmetry{0};
    double run_two_l0_tos_asymmetry_err{0};

    double total_l0_tos_asymmetry{0};
    double total_l0_tos_asymmetry_err{0};
    double weighting_total{0};

    std::vector<double> tos_weightings = {0.20, 0.10, 0.070};

    for (unsigned i{0}; i < tos_weightings.size(); i++)
    {
        weighting_total += tos_weightings[i];
        std::vector<double> tos_result = global_tos_asymmetry_per_pair(generic_inputs, tmva_info, (int) i);

        run_one_l0_tos_asymmetry += tos_weightings[i] * tos_result[0];
        run_one_l0_tos_asymmetry_err += std::pow(tos_weightings[i] * tos_result[1], 2);

        run_two_l0_tos_asymmetry += tos_weightings[i] * tos_result[2];
        run_two_l0_tos_asymmetry_err += std::pow(tos_weightings[i] * tos_result[3], 2);

        total_l0_tos_asymmetry += tos_weightings[i] * tos_result[4];
        total_l0_tos_asymmetry_err += std::pow(tos_weightings[i] * tos_result[5], 2);
    }

    double total_tos_weighting{0.36};

    run_one_l0_tos_asymmetry /= weighting_total;
    run_one_l0_tos_asymmetry *= total_tos_weighting;
    run_one_l0_tos_asymmetry_err = total_tos_weighting
                                   * std::sqrt(run_one_l0_tos_asymmetry_err / std::pow(weighting_total, 2));

    run_two_l0_tos_asymmetry /= weighting_total;
    run_two_l0_tos_asymmetry *= total_tos_weighting;
    run_two_l0_tos_asymmetry_err = total_tos_weighting
                                   * std::sqrt(run_two_l0_tos_asymmetry_err / std::pow(weighting_total, 2));

    total_l0_tos_asymmetry /= weighting_total;
    total_l0_tos_asymmetry *= total_tos_weighting;
    total_l0_tos_asymmetry_err = total_tos_weighting
                                 * std::sqrt(total_l0_tos_asymmetry_err / std::pow(weighting_total, 2));

    std::cout << "Run I TOS Asymmetry: " << run_one_l0_tos_asymmetry << " \\pm "
              << run_one_l0_tos_asymmetry_err << "\n";

    std::cout << "Run II TOS Asymmetry: " << run_two_l0_tos_asymmetry << " \\pm "
              << run_two_l0_tos_asymmetry_err << "\n";

    std::cout << "Total TOS Asymmetry: " << total_l0_tos_asymmetry << " \\pm " << total_l0_tos_asymmetry_err
              << "\n";
}