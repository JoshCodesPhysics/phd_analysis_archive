#include "split_by_year_and_polarity.h"

#include "BinnedSPlot.h"
#include "fit_results.h"
#include "general_model.h"
#include "meson_models.h"
#include "resampling_systematics.h"
#include "signal_plot_toolkit.h"
#include "splot.h"
#include "sweight_fit.h"
#include "tmva_operations.h"

std::vector<std::string> collect_mva_variables(input_data generic_inputs)
{
    std::vector<std::string> mva_variables;
    map_variables mva_var_map;
    int number_of_lines;
    read_variables(mva_var_map, generic_inputs.get_mva_var_path(), number_of_lines);
    std::string delimiter = ",";
    std::string replace_char = "$";

    for (map_variables::const_iterator it = mva_var_map.begin(); it != mva_var_map.end(); ++it)
    {
        // Generating readable objects from the tuple stored in
        // variable_map
        std::string cut_variable = std::get<0>(it->second);
        std::string expression = std::get<1>(it->second);
        int degrees_of_freedom = std::get<2>(it->second);
        int num_variables = std::get<3>(it->second);
        int activation_value = std::get<4>(it->second);

        // Checking for multiple variables and/or degrees of freedom
        int mult_variables = num_variables > 1;
        int mult_dof = degrees_of_freedom > 1;
        std::vector<std::string> temp_variables;
        size_t string_position;

        // Push back multiple variables to a vector string using a comma
        // delimiter if required (e.g, for Ds_TAU,Ds_TAUERR)
        if (mult_variables)
        {
            while ((string_position = cut_variable.find(delimiter)) != std::string::npos)
            {
                // Split the leftmost variable from the input string
                std::string string_token = cut_variable.substr(0, string_position);
                // Convert to TString and append to variable vector
                temp_variables.push_back(string_token);
                // Remove this variable from the temp string
                cut_variable.erase(0, string_position + delimiter.length());
            }
        }

        temp_variables.push_back(cut_variable);
        if (activation_value)
        {
            // Looping through degrees of freedom
            for (int i = 0; i < degrees_of_freedom; i++)
            {
                // Looping through variable_vec
                for (int j = 0; j < num_variables; j++)
                {
                    // If there are multiple degrees of freedom
                    // (e.g, p1_PT, p2_PT e.t.c) then replace the
                    // $ sign in the input string with the ith + 1
                    // degree of freedom.

                    // Copy variables to avoid overwriting the
                    // originals
                    std::string variable_copy = temp_variables[j];
                    std::string expression_copy = expression;

                    // Replacing placeholder character $ with
                    // degree of freedom iterator i.
                    if (mult_dof)
                    {
                        boost::replace_all(variable_copy, replace_char, std::to_string(i + 1));
                        boost::replace_all(expression_copy, replace_char, std::to_string(i + 1));
                    }

                    mva_variables.push_back(variable_copy);
                }
            }
        }
    }

    return mva_variables;
}

std::vector<std::string> collect_mva_and_kinematic_variables(input_data generic_inputs)
{
    std::vector<std::string> mva_variables;
    map_variables mva_var_map;
    int number_of_lines;
    read_variables(mva_var_map, generic_inputs.get_mva_var_path(), number_of_lines);
    std::string delimiter = ",";
    std::string replace_char = "$";

    for (map_variables::const_iterator it = mva_var_map.begin(); it != mva_var_map.end(); ++it)
    {
        // Generating readable objects from the tuple stored in
        // variable_map
        std::string cut_variable = std::get<0>(it->second);
        std::string expression = std::get<1>(it->second);
        int degrees_of_freedom = std::get<2>(it->second);
        int num_variables = std::get<3>(it->second);
        int activation_value = std::get<4>(it->second);

        // Checking for multiple variables and/or degrees of freedom
        int mult_variables = num_variables > 1;
        int mult_dof = degrees_of_freedom > 1;
        std::vector<std::string> temp_variables;
        size_t string_position;

        // Push back multiple variables to a vector string using a comma
        // delimiter if required (e.g, for Ds_TAU,Ds_TAUERR)
        if (mult_variables)
        {
            while ((string_position = cut_variable.find(delimiter)) != std::string::npos)
            {
                // Split the leftmost variable from the input string
                std::string string_token = cut_variable.substr(0, string_position);
                // Convert to TString and append to variable vector
                temp_variables.push_back(string_token);
                // Remove this variable from the temp string
                cut_variable.erase(0, string_position + delimiter.length());
            }
        }

        temp_variables.push_back(cut_variable);
        if (activation_value)
        {
            // Looping through degrees of freedom
            for (int i = 0; i < degrees_of_freedom; i++)
            {
                // Looping through variable_vec
                for (int j = 0; j < num_variables; j++)
                {
                    // If there are multiple degrees of freedom
                    // (e.g, p1_PT, p2_PT e.t.c) then replace the
                    // $ sign in the input string with the ith + 1
                    // degree of freedom.

                    // Copy variables to avoid overwriting the
                    // originals
                    std::string variable_copy = temp_variables[j];
                    std::string expression_copy = expression;

                    // Replacing placeholder character $ with
                    // degree of freedom iterator i.
                    if (mult_dof)
                    {
                        boost::replace_all(variable_copy, replace_char, std::to_string(i + 1));
                        boost::replace_all(expression_copy, replace_char, std::to_string(i + 1));
                    }

                    mva_variables.push_back(variable_copy);
                }
            }
        }
    }

    // These are not mva input variables but are useful to SWeight and compare
    for (unsigned i{0}; i < generic_inputs._pidgen_tracks.size(); i++)
    {
        mva_variables.push_back(generic_inputs._pidgen_tracks[i] + "_P");
        mva_variables.push_back(generic_inputs._pidgen_tracks[i] + "_ETA");
        mva_variables.push_back(generic_inputs._pidgen_tracks[i] + "_PIDK");
        mva_variables.push_back(generic_inputs._pidgen_tracks[i] + "_PX");
        mva_variables.push_back(generic_inputs._pidgen_tracks[i] + "_PY");
        mva_variables.push_back(generic_inputs._pidgen_tracks[i] + "_PZ");
    }

    mva_variables.push_back("B0_P");
    mva_variables.push_back("B0_IPCHI2_OWNPV");
    mva_variables.push_back("B0_VCHI2");

    return mva_variables;
}

void collect_all_ntuple_paths(input_data& generic_inputs, tmva_objects tmva_info)
{
    // std::string mcpath = generic_inputs._mc_path_year_polarity;
    // New MC from ganga output
    std::string mcpath = generic_inputs._ganga_storage_path;
    std::string rdpath = generic_inputs._rd_path_year_polarity;
    std::vector<std::string> mags = {"MagUp", "MagDown"};
    std::vector<std::string> shortmags = {"mu", "md"};

    generic_inputs._rd_ntuple_paths.clear();
    generic_inputs._mc_ntuple_paths.clear();

    for (unsigned i{0}; i < tmva_info._specific_years.size(); i++)
    {
        for (std::string mag : mags)
        {
            std::string mc_filename = "11296012_" + tmva_info._specific_years[i] + "_" + mag + ".root";
            if (!gSystem->AccessPathName((mcpath + mc_filename).c_str()))
            {
                generic_inputs._mc_ntuple_paths.push_back(mcpath + mc_filename);
            }
        }

        std::string stripping = generic_inputs._pidgen_stripping_lines[i];
        std::string rd_filestem = "B2DD_" + tmva_info._specific_years[i] + "_" + stripping + "_";
        for (std::string mag : shortmags)
        {
            for (int j{0}; j < generic_inputs._pidgen_data_counts[i]; j++)
            {
                std::string rd_filename = rd_filestem + mag + "." + std::to_string(j) + ".root";
                if (!gSystem->AccessPathName((rdpath + rd_filename).c_str()))
                {
                    generic_inputs._rd_ntuple_paths.push_back(rdpath + rd_filename);
                }
            }
        }
    }
}

void add_charge_blinded_branches_to_two_nodes(
    ROOT::RDF::RNode& magup_node,
    ROOT::RDF::RNode& magdown_node,
    tmva_objects tmva_info,
    int seed = -1
)
{
    // Generate keys from run, event and candidate number,
    // add keys to map, add key distribution to node, generate charge map
    // with keys, add randomised charge branches to both nodes

    std::vector<std::vector<randomkey_t>> keys_magup(std::max(1u, ROOT::GetThreadPoolSize()));

    auto add_key_magup = [&keys_magup](
                             unsigned slot,
                             const uint& run_number,
                             const unsigned long long& event_number,
                             const uint& candidate_number
                         ) mutable
    {
        keys_magup[slot].emplace_back(std::make_tuple(run_number, event_number, candidate_number));
    };

    std::vector<std::vector<randomkey_t>> keys_magdown(std::max(1u, ROOT::GetThreadPoolSize()));

    auto add_key_magdown = [&keys_magdown](
                               unsigned slot,
                               const uint& run_number,
                               const unsigned long long& event_number,
                               const uint& candidate_number
                           ) mutable
    {
        keys_magdown[slot].emplace_back(std::make_tuple(run_number, event_number, candidate_number));
    };

    // Adding randomised charge-blinded distribution
    magup_node.ForeachSlot(add_key_magup, {"runNumber", "eventNumber", "nCandidate"});

    magdown_node.ForeachSlot(add_key_magdown, {"runNumber", "eventNumber", "nCandidate"});

    std::map<randomkey_t, int> charge_map_magup;
    for (const auto& key_in_slot : keys_magup)
    {
        for (const auto& key : key_in_slot)
        {
            charge_map_magup[key] = 0;
        }
    }

    std::map<randomkey_t, int> charge_map_magdown;
    for (const auto& key_in_slot : keys_magdown)
    {
        for (const auto& key : key_in_slot)
        {
            charge_map_magdown[key] = 0;
        }
    }
    if (seed < 0)
    {
        magdown_node = add_charge_blinded_branch(tmva_info, magdown_node, charge_map_magdown);
        magup_node = add_charge_blinded_branch(tmva_info, magup_node, charge_map_magup);
    }
    else
    {
        magdown_node = add_charge_blinded_branch(tmva_info, magdown_node, charge_map_magdown, seed);

        magup_node = add_charge_blinded_branch(tmva_info, magup_node, charge_map_magup, seed);
    }
}

void split_by_year_and_polarity(input_data generic_inputs, tmva_objects tmva_info)
{
    // Split input files by year and polarity

    std::cout << "Preparing columns...\n";
    std::vector<std::string> columns_to_snapshot_mc = {
        "B0_DTF_M_Bc",
        "B0_IPCHI2_OWNPV",
        "B0_DTF_CHI2",
        "Ds_M",
        "Dm_M",
        "B0_PT",
        "B0_PZ",
        "B0_P",
        "B0_ETA",
        "p3_ID",
        "Dm_FDCHI2_Z",
        "Ds_FDCHI2_Z"
    };

    std::vector<std::string> columns_to_snapshot_rd = {
        "B0_DTF_M_Bc",
        "B0_IPCHI2_OWNPV",
        "B0_DTF_CHI2",
        "Ds_M",
        "Dm_M",
        "B0_PT",
        "B0_PZ",
        "B0_P",
        "B0_ETA",
        "runNumber",
        "eventNumber",
        "nCandidate",
        "B0_SWEIGHT",
        "Dm_FDCHI2_Z",
        "Ds_FDCHI2_Z"
    };

    // if (tmva_info._preselection_only) {
    //   columns_to_snapshot_rd.erase(columns_to_snapshot_rd.end() - 2,
    //   columns_to_snapshot_rd.end());
    // }

    if (generic_inputs._add_ntracks)
    {
        columns_to_snapshot_mc.push_back("nTracks");
        // columns_to_snapshot_rd.push_back("nTracks");
    }

    // Need to add mva variables to this
    std::vector<std::string> mva_variables = collect_mva_and_kinematic_variables(generic_inputs);

    for (unsigned i{0}; i < mva_variables.size(); i++)
    {
        columns_to_snapshot_mc.push_back(mva_variables[i]);
        columns_to_snapshot_rd.push_back(mva_variables[i]);
    }

    std::vector<std::string> track_kinematics = {"_P", "_ETA", "_PX", "_PY", "_PZ", "_PE"};
    for (unsigned i{0}; i < generic_inputs._pidgen_tracks.size(); i++)
    {
        std::string track = generic_inputs._pidgen_tracks[i];
        for (unsigned j{0}; j < track_kinematics.size(); j++)
        {
            std::string track_var = track + track_kinematics[j];
            columns_to_snapshot_mc.push_back(track_var);
            columns_to_snapshot_rd.push_back(track_var);
        }
        columns_to_snapshot_mc.push_back(track + "_L0HadronDecision_TOS");
        columns_to_snapshot_mc.push_back(track + "_L0HadronDecision_TIS");
        columns_to_snapshot_mc.push_back(track + "_L0Global_TOS");
        columns_to_snapshot_mc.push_back(track + "_L0Global_TIS");
        columns_to_snapshot_mc.push_back(track + "_TRUEID");

        columns_to_snapshot_rd.push_back(track + "_L0HadronDecision_TOS");
        columns_to_snapshot_rd.push_back(track + "_L0HadronDecision_TIS");
        columns_to_snapshot_rd.push_back(track + "_L0Global_TOS");
        columns_to_snapshot_rd.push_back(track + "_L0Global_TIS");
    }

    columns_to_snapshot_mc.push_back("B0_L0HadronDecision_TOS");
    columns_to_snapshot_mc.push_back("B0_L0HadronDecision_TIS");
    columns_to_snapshot_mc.push_back("B0_L0Global_TOS");
    columns_to_snapshot_mc.push_back("B0_L0Global_TIS");
    columns_to_snapshot_mc.push_back("B0_BKGCAT");

    columns_to_snapshot_mc.push_back("B0_Hlt1TrackAllL0Decision_TOS");
    columns_to_snapshot_mc.push_back("B0_Hlt1TrackMVADecision_TOS");
    columns_to_snapshot_mc.push_back("B0_Hlt1TrackMVADecision_TOS");

    columns_to_snapshot_mc.push_back("B0_Hlt2Topo2BodyDecision_TOS");
    columns_to_snapshot_mc.push_back("B0_Hlt2Topo3BodyDecision_TOS");
    columns_to_snapshot_mc.push_back("B0_Hlt2Topo4BodyDecision_TOS");

    columns_to_snapshot_mc.push_back("B0_Hlt2Topo2BodyBBDTDecision_TOS");
    columns_to_snapshot_mc.push_back("B0_Hlt2Topo3BodyBBDTDecision_TOS");
    columns_to_snapshot_mc.push_back("B0_Hlt2Topo4BodyBBDTDecision_TOS");

    columns_to_snapshot_rd.push_back("B0_L0HadronDecision_TOS");
    columns_to_snapshot_rd.push_back("B0_L0HadronDecision_TIS");
    columns_to_snapshot_rd.push_back("B0_L0Global_TOS");
    columns_to_snapshot_rd.push_back("B0_L0Global_TIS");

    columns_to_snapshot_rd.push_back("B0_Hlt1TrackAllL0Decision_TOS");
    columns_to_snapshot_rd.push_back("B0_Hlt1TrackMVADecision_TOS");
    columns_to_snapshot_rd.push_back("B0_Hlt1TrackMVADecision_TOS");

    columns_to_snapshot_rd.push_back("B0_Hlt2Topo2BodyDecision_TOS");
    columns_to_snapshot_rd.push_back("B0_Hlt2Topo3BodyDecision_TOS");
    columns_to_snapshot_rd.push_back("B0_Hlt2Topo4BodyDecision_TOS");

    columns_to_snapshot_rd.push_back("B0_Hlt2Topo2BodyBBDTDecision_TOS");
    columns_to_snapshot_rd.push_back("B0_Hlt2Topo3BodyBBDTDecision_TOS");
    columns_to_snapshot_rd.push_back("B0_Hlt2Topo4BodyBBDTDecision_TOS");

    int number_of_branches = tmva_info._new_cb_branches;
    // For charge blinded branches
    std::vector<int> unique_seeds(number_of_branches);
    std::iota(std::begin(unique_seeds), std::end(unique_seeds), 1);

    if (number_of_branches > 1)
    {
        for (unsigned i{0}; i < unique_seeds.size(); i++)
        {
            std::string branch_addon = std::to_string(i + 1);
            columns_to_snapshot_rd.push_back(tmva_info._id_branch + branch_addon);
            columns_to_snapshot_mc.push_back(tmva_info._id_branch + branch_addon);
        }
    }
    else
    {
        columns_to_snapshot_rd.push_back(tmva_info._id_branch + "1");
        columns_to_snapshot_mc.push_back(tmva_info._id_branch + "1");
    }
    columns_to_snapshot_rd.push_back(tmva_info._real_charge_branch);

    std::map<std::string, int> mc_map;
    std::map<std::string, int> rd_map;

    for (unsigned i{0}; i < columns_to_snapshot_mc.size(); i++)
    {
        mc_map[columns_to_snapshot_mc[i]]++;
    }

    for (unsigned i{0}; i < columns_to_snapshot_rd.size(); i++)
    {
        rd_map[columns_to_snapshot_rd[i]]++;
    }

    columns_to_snapshot_mc.clear();
    columns_to_snapshot_rd.clear();
    for (auto& columns : mc_map)
    {
        columns_to_snapshot_mc.push_back(columns.first);
    }

    for (auto& columns : rd_map)
    {
        columns_to_snapshot_rd.push_back(columns.first);
    }

    std::cout << "MC columns for snapshotting (most of which are being "
                 "snapshotted for data): \n";
    for (unsigned i{0}; i < columns_to_snapshot_mc.size(); i++)
    {
        std::cout << columns_to_snapshot_mc[i] << "\n";
    }

    // std::string mcpath = generic_inputs._mc_path_year_polarity;
    // New MC from ganga output
    std::string mcpath = generic_inputs._ganga_storage_path;

    std::string rdpath = generic_inputs._rd_path_year_polarity;
    std::string_view tree = generic_inputs.get_path(false, true);
    std::string output_dir = generic_inputs._output_rootfile_dir + "split_mc_rd_data/";
    std::filesystem::create_directories(output_dir.c_str());

    std::string b0_eta_expression = "atanh(B0_PZ/B0_P)";
    std::string preselection_string = tmva_info._preselection_only ? "_Preselected" : "";

    std::string dm_fdchi2_expression{"(z1_ORIVX_Z - Dm_ORIVX_Z)/sqrt((z1_ORIVX_ZERR * z1_ORIVX_ZERR) + "
                                     "(Dm_ORIVX_ZERR * Dm_ORIVX_ZERR))"};
    std::string ds_fdchi2_expression{"(p1_ORIVX_Z - Ds_ORIVX_Z)/sqrt((p1_ORIVX_ZERR * p1_ORIVX_ZERR) + "
                                     "(Ds_ORIVX_ZERR * Ds_ORIVX_ZERR))"};

    std::cout << "Beginning polarity and year snapshotting...\n";
    for (unsigned i{0}; i < tmva_info._specific_years.size(); i++)
    {
        std::string year = tmva_info._specific_years[i];
        std::cout << "Creating MagUp and MagDown data and MC files for " << year << ".\n";

        // MC snapshots
        std::string magup_mc_filename = "11296012_" + year + "_MagUp.root";
        std::string magdown_mc_filename = "11296012_" + year + "_MagDown.root";

        // bool run_one_or_two =
        // (year.compare("2011") == 0 || year.compare("2012") == 0);

        // For random charge branches
        if (!gSystem->AccessPathName((mcpath + magup_mc_filename).c_str())
            && !gSystem->AccessPathName((mcpath + magdown_mc_filename).c_str()))
        {
            ROOT::RDF::RNode magup_node = ROOT::RDataFrame(tree, (mcpath + magup_mc_filename).c_str())
                                              .Filter("true");

            if (!tmva_info._preselection_only)
            {
                magup_node = apply_mva(tmva_info, magup_node, tmva_info._mva_name);
            }

            magup_node = magup_node.Define("Dm_FDCHI2_Z", dm_fdchi2_expression.c_str());
            magup_node = magup_node.Define("Ds_FDCHI2_Z", ds_fdchi2_expression.c_str());

            // No MVA selection, MC selection
            // PIDK selection option chosen in config file
            std::string mc_selection = generate_selection(tmva_info, true, !(tmva_info._preselection_only));

            std::cout << "MC selection: " << mc_selection << "\n";

            magup_node = magup_node.Filter(mc_selection);

            ROOT::RDF::RNode magdown_node = ROOT::RDataFrame(tree, (mcpath + magdown_mc_filename).c_str())
                                                .Filter("true");


            if (!tmva_info._preselection_only)
            {
                magdown_node = apply_mva(tmva_info, magdown_node, tmva_info._mva_name);
            }

            magdown_node = magdown_node.Define("Dm_FDCHI2_Z", dm_fdchi2_expression.c_str());
            magdown_node = magdown_node.Define("Ds_FDCHI2_Z", ds_fdchi2_expression.c_str());

            magdown_node = magdown_node.Filter(mc_selection);

            if (number_of_branches <= 1)
            {
                add_charge_blinded_branches_to_two_nodes(magup_node, magdown_node, tmva_info);
            }
            else
            {
                std::cout << "Defining " << number_of_branches
                          << " new random"
                             " charge branches\n";

                for (unsigned j{0}; j < unique_seeds.size(); j++)
                {
                    add_charge_blinded_branches_to_two_nodes(magup_node, magdown_node, tmva_info, unique_seeds[j]);
                }
            }

            std::cout << "Snapshotting " << magdown_mc_filename << "\n";
            std::string newfile = output_dir + "B2DD_MagDown_MC_" + year + "_OutputFile" + preselection_string
                                  + ".root";

            magdown_node.Define("B0_ETA", b0_eta_expression).Snapshot(tree, newfile.c_str(), columns_to_snapshot_mc);

            std::cout << "Snapshotting " << magup_mc_filename << "\n";
            newfile = output_dir + "B2DD_MagUp_MC_" + year + "_OutputFile" + preselection_string + ".root";

            magup_node.Define("B0_ETA", b0_eta_expression).Snapshot(tree, newfile.c_str(), columns_to_snapshot_mc);

            std::cout << "MC is done for " << year << "...\n";
        }
        else
        {
            std::cout << "MC cannot be found in " << mcpath << "for both polarities during " << year << "\n";
        }
        // --------------------- Data snapshots ------------------ :
        std::string stripping = generic_inputs._pidgen_stripping_lines[i];
        std::string magup_rd_filestem = "B2DD_" + year + "_" + stripping + "_mu.";
        std::string magdown_rd_filestem = "B2DD_" + year + "_" + stripping + "_md.";

        std::vector<std::string> magup_rd_files;
        std::vector<std::string> magdown_rd_files;
        for (int j{0}; j < generic_inputs._pidgen_data_counts[i]; j++)
        {
            std::string magup = rdpath + magup_rd_filestem + std::to_string(j) + ".root";
            std::string magdown = rdpath + magdown_rd_filestem + std::to_string(j) + ".root";

            if (!gSystem->AccessPathName(magup.c_str()))
            {
                std::cout << "Snapshotting: " << magup << "\n";
                magup_rd_files.push_back(magup);
            }
            else
            {
                std::cout << magup
                          << " could not be found. "
                             "It is okay to not have 1:1 match of magup and magdown\n";
            }


            if (!gSystem->AccessPathName(magdown.c_str()))
            {
                std::cout << "Snapshotting: " << magdown << "\n";
                magdown_rd_files.push_back(magdown);
            }
            else
            {
                std::cout << magdown
                          << " could not be found. "
                             "It is okay to not have 1:1 match of magup and magdown\n";
            }
        }

        std::string magup_newfile = output_dir + "B2DD_MagUp_RD_" + year + "_OutputFile" + preselection_string
                                    + ".root";
        std::string magdown_newfile = output_dir + "B2DD_MagDown_RD_" + year + "_OutputFile"
                                      + preselection_string + ".root";

        ROOT::RDataFrame magup_df(tree, magup_rd_files);
        ROOT::RDF::RNode magup_node = magup_df;

        magup_node = magup_node.Define("Dm_FDCHI2_Z", dm_fdchi2_expression.c_str());
        magup_node = magup_node.Define("Ds_FDCHI2_Z", ds_fdchi2_expression.c_str());

        if (!tmva_info._preselection_only)
        {
            magup_node = apply_mva(tmva_info, magup_node, tmva_info._mva_name);
        }

        // No MVA selection
        // PIDK selection option chosen in config file
        std::string data_selection = generate_selection(tmva_info, false, !(tmva_info._preselection_only));

        std::cout << "Data selection: " << data_selection << "\n";

        std::cout << "MagUp Count Before Selection: " << *(magup_node.Count()) << "\n";
        magup_node = magup_node.Filter(data_selection);
        std::cout << "MagUp Count After Selection: " << *(magup_node.Count()) << "\n";

        ROOT::RDataFrame magdown_df(tree, magdown_rd_files);
        ROOT::RDF::RNode magdown_node = magdown_df;

        magdown_node = magdown_node.Define("Dm_FDCHI2_Z", dm_fdchi2_expression.c_str());
        magdown_node = magdown_node.Define("Ds_FDCHI2_Z", ds_fdchi2_expression.c_str());

        if (!tmva_info._preselection_only)
        {
            magdown_node = apply_mva(tmva_info, magdown_node, tmva_info._mva_name);
        }

        magdown_node = magdown_node.Filter(data_selection);

        std::cout << "Adding randomised charge blinded branch to snapshot"
                     "...\n";

        if (number_of_branches <= 1)
        {
            add_charge_blinded_branches_to_two_nodes(magup_node, magdown_node, tmva_info);
        }
        else
        {
            std::cout << "Defining " << number_of_branches
                      << " new random"
                         " charge branches\n";

            for (unsigned j{0}; j < unique_seeds.size(); j++)
            {
                add_charge_blinded_branches_to_two_nodes(magup_node, magdown_node, tmva_info, unique_seeds[j]);
            }
        }

        // Need to add MVA selection to the MC snapshots
        if (generic_inputs._snap_sweights)
        {
            // MAGUP
            std::cout << "Snapshotting SWeights for " << year << " dataset...\n";

            // Generating fit objects
            TH1D* histogram = generate_histogram(magup_node, generic_inputs);
            RooRealVar* observable = generate_observable(generic_inputs);
            const char* data_type = generate_data_type(generic_inputs).c_str();
            RooDataHist* roo_data_hist = new RooDataHist(data_type, data_type, RooArgList(*observable), histogram);

            general_model* model = new bmeson_model(generic_inputs, observable, "model_for_sweights");

            RooAbsArg* sig_yield = model->get_signal_yield();
            // comb and hilldini
            RooArgList* backgrounds = model->get_background_yields();

            RooFitResult* fit_result = model->fit_to_hist(generic_inputs, roo_data_hist);

            std::cout << "\nFit Results: \n";
            fit_result->printValue(std::cout);
            std::cout << "\n";

            check_fit_convergence(fit_result, generic_inputs);

            RooArgList* observable_and_yields = new RooArgList(*observable, *sig_yield);
            int arg_size{backgrounds->getSize()};

            for (int i{0}; i < arg_size; i++)
            {
                observable_and_yields->add(*(backgrounds->at(i)));
            }

            fit_objects magup_objs(histogram, observable_and_yields, roo_data_hist, model, fit_result, &magup_node);

            apply_sweights(generic_inputs, tmva_info, magup_node, magup_objs)[0]
                ->Define("B0_ETA", b0_eta_expression)
                .Snapshot(tree, magup_newfile.c_str(), columns_to_snapshot_rd);

            // MAGUP DELETES
            delete histogram;
            delete sig_yield;
            delete fit_result;
            delete roo_data_hist;

            // Generating fit objects
            histogram = generate_histogram(magdown_node, generic_inputs);
            observable = generate_observable(generic_inputs);
            data_type = generate_data_type(generic_inputs).c_str();
            roo_data_hist = new RooDataHist(data_type, data_type, RooArgList(*observable), histogram);

            model = new bmeson_model(generic_inputs, observable, "model_for_sweights");

            sig_yield = model->get_signal_yield();
            // comb and hilldini
            backgrounds = model->get_background_yields();

            fit_result = model->fit_to_hist(generic_inputs, roo_data_hist);

            std::cout << "\nFit Results: \n";
            fit_result->printValue(std::cout);
            std::cout << "\n";

            check_fit_convergence(fit_result, generic_inputs);

            observable_and_yields = new RooArgList(*observable, *sig_yield);

            for (int i{0}; i < arg_size; i++)
            {
                observable_and_yields->add(*(backgrounds->at(i)));
            }

            fit_objects
                magdown_objs(histogram, observable_and_yields, roo_data_hist, model, fit_result, &magdown_node);

            apply_sweights(generic_inputs, tmva_info, magdown_node, magdown_objs)[0]
                ->Define("B0_ETA", b0_eta_expression)
                .Snapshot(tree, magdown_newfile.c_str(), columns_to_snapshot_rd);

            // MAGDOWN DELTES
            delete histogram;
            delete sig_yield;
            delete fit_result;
            delete roo_data_hist;
        }
        else
        {
            magup_node.Define("B0_ETA", b0_eta_expression)
                .Snapshot(tree, magup_newfile.c_str(), columns_to_snapshot_rd);
            magdown_node.Define("B0_ETA", b0_eta_expression)
                .Snapshot(tree, magdown_newfile.c_str(), columns_to_snapshot_rd);
        }

        std::cout << "Data is done for " << year << "...\n";
    }
}

void split_data_collection_loop(
    input_data& generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::vector<std::string>>& properties,
    std::vector<std::vector<std::string>>& combined_properties,
    std::vector<std::string> years,
    std::string file_type,
    std::string output_dir
)
{
    bool mc_or_data_collection = file_type.compare("_MC_") == 0;
    for (unsigned i{0}; i < tmva_info._specific_polarities.size(); i++)
    {
        for (unsigned j{0}; j < years.size(); j++)
        {
            properties[i * (int) years.size() + j] = {years[j], tmva_info._specific_polarities[i]};

            if (mc_or_data_collection && tmva_info._mc_years.size() < 6)
            {
                combined_properties[i * (int) years.size() + j] = properties[i * (int) years.size() + j];
            }
            else
            {
                if (j % 2 == 0 && j < years.size() - 1)
                {
                    combined_properties[i * (int) (years.size() / 2) + j / 2] = {
                        (years[j] + ", " + years[j + 1]),
                        tmva_info._specific_polarities[i]
                    };
                }
                else if (j % 2 == 0 && j == years.size() - 1)
                {
                    combined_properties[i * (int) (years.size() / 2) + j / 2] = {
                        years[j],
                        tmva_info._specific_polarities[i]
                    };
                }
            }
            std::string preselected_reweighted;
            if (mc_or_data_collection)
            {
                preselected_reweighted = generic_inputs._data_collection_option == 4 ? "_Preselected_Reweighted"
                                                                                     : "";
            }
            else
            {
                preselected_reweighted = (generic_inputs._data_collection_option == 4) ? "_Preselected" : "";
            }


            std::string path = output_dir + "B2DD_" + tmva_info._specific_polarities[i] + file_type + years[j]
                               + "_OutputFile" + preselected_reweighted + ".root";
            if (!gSystem->AccessPathName(path.c_str()))
            {
                if (mc_or_data_collection)
                {
                    generic_inputs._mc_ntuple_paths[i * (int) years.size() + j] = path;
                }
                else
                {
                    generic_inputs._rd_ntuple_paths[i * (int) years.size() + j] = path;
                }
                std::cout << "Adding " + path + " to dataset lists...\n";
            }
            else
            {
                std::cout << "File " << path << " not found.\n";
                exit(0);
            }
        }
    }
}

void collect_split_collated_data(
    input_data& generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::vector<std::string>>& data_properties,
    std::vector<std::vector<std::string>>& data_combined_properties,
    std::vector<std::vector<std::string>>& mc_properties,
    std::vector<std::vector<std::string>>& mc_combined_properties
)
{
    // Collect all datasets that have been split by
    // split_by_year_and_polarity(...) and possibly filtered by the optimal
    // selection

    std::string output_dir = generic_inputs._output_rootfile_dir + "split_mc_rd_data/";

    generic_inputs._rd_ntuple_paths.clear();
    generic_inputs._mc_ntuple_paths.clear();

    std::vector<std::string> data_years = tmva_info._specific_years;
    std::vector<std::string> mc_years = tmva_info._mc_years;

    int num_data_files = tmva_info._specific_polarities.size() * tmva_info._specific_years.size();
    int num_mc_files = tmva_info._specific_polarities.size() * tmva_info._mc_years.size();

    generic_inputs._mc_ntuple_paths = std::vector<std::string>(num_mc_files, "");
    generic_inputs._rd_ntuple_paths = std::vector<std::string>(num_data_files, "");

    data_properties = std::vector<std::vector<std::string>>(num_data_files);
    mc_properties = std::vector<std::vector<std::string>>(num_mc_files);

    data_combined_properties = std::vector<std::vector<std::string>>(
        tmva_info._specific_polarities.size() * tmva_info._specific_years.size() / 2
    );
    mc_combined_properties = std::vector<std::vector<std::string>>(
        tmva_info._specific_polarities.size() * (int) (tmva_info._mc_years.size() / 2)
    );

    std::string mc_file_type = "_MC_";
    std::string data_file_type = "_RD_";

    split_data_collection_loop(
        generic_inputs,
        tmva_info,
        mc_properties,
        mc_combined_properties,
        tmva_info._mc_years,
        mc_file_type,
        output_dir
    );

    split_data_collection_loop(
        generic_inputs,
        tmva_info,
        data_properties,
        data_combined_properties,
        tmva_info._specific_years,
        data_file_type,
        output_dir
    );
}

void collate_split_data(input_data generic_inputs, tmva_objects tmva_info)
{
    // Put all split (and preselected, weighted) data into one file for
    // MVA training

    std::vector<std::vector<std::string>> data_properties, data_combined_properties, mc_properties,
        combined_mc_properties;

    generic_inputs._data_collection_option = 4;
    collect_split_collated_data(
        generic_inputs,
        tmva_info,
        data_properties,
        data_combined_properties,
        mc_properties,
        combined_mc_properties
    );

    ROOT::RDataFrame data(generic_inputs._decay_tree, generic_inputs._rd_ntuple_paths);
    ROOT::RDataFrame mc(generic_inputs._decay_tree, generic_inputs._mc_ntuple_paths);

    std::cout << "Snapshotting all data and MC split files into "
                 "two collated files\n";

    data.Snapshot(
        generic_inputs._decay_tree,
        (generic_inputs._output_rootfile_dir + "B2DD_Collated_RD_OutputFile.root").c_str(),
        data.GetColumnNames()
    );

    mc.Snapshot(
        generic_inputs._decay_tree,
        (generic_inputs._output_rootfile_dir + "B2DD_Collated_MC_OutputFile.root").c_str(),
        mc.GetColumnNames()
    );
}

void refilter_and_process_split_data(input_data generic_inputs, tmva_objects tmva_info)
{
    // Apply MVA and optimal selection to preselected split data, preserving
    // MC weights, random charges and sweights

    tmva_info._preselection_only = false;
    std::vector<std::vector<std::string>> data_properties, data_combined_properties, mc_properties,
        combined_mc_properties;

    collect_split_collated_data(
        generic_inputs,
        tmva_info,
        data_properties,
        data_combined_properties,
        mc_properties,
        combined_mc_properties
    );

    // Fixing optimal selection
    tmva_info._preselection_only = false;

    for (unsigned i{0}; i < generic_inputs._mc_ntuple_paths.size(); i++)
    {
        std::string mc_path = generic_inputs._mc_ntuple_paths[i];
        mc_path.erase(mc_path.size() - 5, mc_path.size() - 1);
        mc_path += "_Preselected_Reweighted.root";
        std::cout << "Refiltering and processing " << mc_path << "\n";

        ROOT::RDataFrame mc(generic_inputs._decay_tree, mc_path.c_str());
        ROOT::RDF::RNode node = apply_mva(tmva_info, mc.Filter("true"), tmva_info._mva_name);
        std::string mc_selection = generate_selection(tmva_info, true, true);

        node = node.Filter(mc_selection);

        std::vector<std::string> columns_to_snapshot = mc.GetColumnNames();

        // columns_to_snapshot.push_back("p3_ID_CB1");
        // columns_to_snapshot.push_back("B0_SWEIGHT");

        // Give normal name
        node.Snapshot(generic_inputs._decay_tree, generic_inputs._mc_ntuple_paths[i].c_str(), columns_to_snapshot);
    }

    for (unsigned i{0}; i < generic_inputs._rd_ntuple_paths.size(); i++)
    {
        std::string rd_path = generic_inputs._rd_ntuple_paths[i];
        rd_path.erase(rd_path.size() - 5, rd_path.size() - 1);
        rd_path += "_Preselected.root";
        std::cout << "Refiltering and processing " << rd_path << "\n";

        ROOT::RDataFrame data(generic_inputs._decay_tree, rd_path.c_str());
        ROOT::RDF::RNode node = apply_mva(tmva_info, data.Filter("true"), tmva_info._mva_name);
        std::string data_selection = generate_selection(tmva_info, false, true);

        node = node.Filter(data_selection);

        std::vector<std::string> columns_to_snapshot = data.GetColumnNames();

        node.Snapshot(generic_inputs._decay_tree, generic_inputs._rd_ntuple_paths[i].c_str(), columns_to_snapshot);
    }

    std::cout << "\n---------- JUST TO BE CLEAR --------------\n";
    std::cout << "Does not save the MLP but uses it in the optimal selection"
                 ". Not required after selection is applied.\n";
}

void refilter_with_indiv_pidk_req_and_process_split_data(input_data generic_inputs, tmva_objects tmva_info)
{
    // Apply MVA and optimal selection to preselected split data, preserving
    // MC weights, random charges and sweights

    tmva_info._preselection_only = false;
    std::vector<std::vector<std::string>> data_properties, data_combined_properties, mc_properties,
        combined_mc_properties;

    collect_split_collated_data(
        generic_inputs,
        tmva_info,
        data_properties,
        data_combined_properties,
        mc_properties,
        combined_mc_properties
    );

    // Fixing optimal selection
    tmva_info._preselection_only = false;
    tmva_info._include_pidk_req = true;
    std::vector<std::string> indiv_track_reqs = {"p1_req", "p2_req", "p3_req", "z1_req", "z2_req", "z3_req"};

    for (unsigned i{0}; i < generic_inputs._mc_ntuple_paths.size(); i++)
    {
        std::cout << "Refiltering, resampling and processing " << generic_inputs._mc_ntuple_paths[i] << "\n";

        ROOT::RDataFrame mc(generic_inputs._decay_tree, generic_inputs._mc_ntuple_paths[i]);
        ROOT::RDF::RNode node = apply_mva(tmva_info, mc.Filter("true"), tmva_info._mva_name);
        std::vector<std::string> columns_to_snapshot = mc.GetColumnNames();


        for (int j{0}; j < 6; j++)
        {
            std::string path = generic_inputs._mc_ntuple_paths[i];
            path.erase(path.size() - 5, path.size() - 1);
            path += "_" + indiv_track_reqs[j] + ".root";
            std::cout << "Creating, refiltering resampling " << path << "...\n";

            tmva_info._indiv_track_req = j;
            std::string mc_selection = generate_selection(tmva_info, true, true);
            node = node.Filter(mc_selection);
            generate_seeded_files_indiv_track(generic_inputs, tmva_info, node, path);
        }
    }
    std::cout << "Finished refiltering and splitting indiv PID track "
                 "requirement MC samples\n";

    std::cout << "\n---------- JUST TO BE CLEAR --------------\n";
    std::cout << "Does not save the MLP but uses it in the optimal selection"
                 ". Not required after selection is applied.\n";
}

void cross_check_collection_loop(
    input_data& generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::vector<std::string>>& properties,
    std::vector<std::vector<std::string>>& combined_properties,
    std::vector<std::string> scales,
    std::vector<std::string> variables,
    std::vector<std::string> tracks,
    std::vector<std::string> years,
    std::string file_type,
    std::string output_dir
)
{
    // To employ in collect_cross_check_data

    int file_count{0};
    int result_count{0};
    std::cout << "Properties total size: " << properties.size() << "\n";
    for (unsigned i{0}; i < variables.size(); i++)
    {
        for (unsigned j{0}; j < tracks.size(); j++)
        {
            for (unsigned k{0}; k < scales.size(); k++)
            {
                combined_properties[result_count] = {scales[k], variables[i], tracks[j]};
                result_count++;
                for (unsigned l{0}; l < years.size(); l++)
                {
                    for (unsigned m{0}; m < tmva_info._specific_polarities.size(); m++)
                    {
                        properties[file_count] =
                            {years[l], tmva_info._specific_polarities[m], scales[k], variables[i], tracks[j]};

                        std::string path = output_dir + "B2DD_" + tmva_info._specific_polarities[m]
                                           + file_type + years[l] + "_OutputFile" + "_" + scales[k] + "_"
                                           + variables[i] + "_FOR_" + tracks[j] + ".root";
                        if (!gSystem->AccessPathName(path.c_str()))
                        {
                            if (file_type.compare("_MC_") == 0)
                            {
                                generic_inputs._mc_ntuple_paths[file_count] = path;
                            }
                            else
                            {
                                generic_inputs._rd_ntuple_paths[file_count] = path;
                            }
                            std::cout << "Adding " + path
                                             + " to dataset lists..."
                                               "\n";
                        }
                        else
                        {
                            std::cout << "Could not find " << path << "\n"
                                      << "Exiting...\n";
                            exit(0);
                        }
                        file_count++;
                    }
                }
            }
        }
    }
}

void collect_cross_check_data(
    input_data& generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::vector<std::string>>& data_properties,
    std::vector<std::vector<std::string>>& combined_data_properties,
    std::vector<std::vector<std::string>>& mc_properties,
    std::vector<std::vector<std::string>>& combined_mc_properties
)
{
    // Collect all real datasets that have been split by
    // split_snapshotted_data_into_thirds

    std::string output_dir = generic_inputs._output_rootfile_dir + "split_mc_rd_data/";

    generic_inputs._rd_ntuple_paths.clear();
    generic_inputs._mc_ntuple_paths.clear();

    std::vector<std::string> scales = {"LOW", "LOW_MEDIUM", "MEDIUM", "HIGH_MEDIUM", "HIGH"};
    std::vector<std::string> variables = {"PT", "ETA"};
    std::vector<std::string> tracks = {"P1", "P2", "Z1"};

    std::vector<std::string> data_years = tmva_info._specific_years;
    std::vector<std::string> mc_years = tmva_info._mc_years;
    std::string data_file_type = "_RD_";
    std::string mc_file_type = "_MC_";

    int num_files_stem = (int) (scales.size() * variables.size() * tracks.size()
                                * tmva_info._specific_polarities.size());
    int num_data_files = num_files_stem * tmva_info._specific_years.size();
    int num_mc_files = num_files_stem * tmva_info._mc_years.size();

    generic_inputs._mc_ntuple_paths = std::vector<std::string>(num_mc_files, "");
    generic_inputs._rd_ntuple_paths = std::vector<std::string>(num_data_files, "");

    data_properties = std::vector<std::vector<std::string>>(num_data_files);
    mc_properties = std::vector<std::vector<std::string>>(num_mc_files);

    int num_combined_results = (int) (scales.size() * variables.size() * tracks.size());
    combined_data_properties = std::vector<std::vector<std::string>>(num_combined_results);
    combined_mc_properties = std::vector<std::vector<std::string>>(num_combined_results);

    cross_check_collection_loop(
        generic_inputs,
        tmva_info,
        mc_properties,
        combined_mc_properties,
        scales,
        variables,
        tracks,
        tmva_info._mc_years,
        mc_file_type,
        output_dir
    );

    cross_check_collection_loop(
        generic_inputs,
        tmva_info,
        data_properties,
        combined_data_properties,
        scales,
        variables,
        tracks,
        tmva_info._specific_years,
        data_file_type,
        output_dir
    );
}

double
interpolate(double current_cut, double previous_cut, int current_count, int previous_count, int target_count)
{
    // Interpolate

    double cut_difference = current_cut - previous_cut;
    int sign = cut_difference >= 0 ? 1 : -1;

    std::cout << "Total events, current count, previous "
                 "count, current cut, previous cut, cut difference: "
              << target_count << ", " << current_count << ", " << previous_count << ", " << current_cut
              << ", " << previous_cut << ", " << cut_difference << "\n";

    return current_cut
           - sign * fabs(1.0 * (target_count - current_count) / (1.0 * previous_count - current_count))
                 * fabs(cut_difference);
}

void n_dimensional_split_and_snapshot(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::string filestem,
    std::vector<std::string> desired_tracks,
    std::string variable_type,
    ROOT::RDataFrame& rdf
)
{
    // Split track variable by density into thirds for cross checks

    std::vector<std::string> track_vars(desired_tracks.size(), "");
    for (unsigned j{0}; j < desired_tracks.size(); j++)
    {
        track_vars[j] = desired_tracks[j] + "_" + variable_type;
    }

    std::vector<double> variable_maxes;
    if (variable_type == "PT")
    {
        variable_maxes = std::vector<double>(track_vars.size(), 5600);
    }
    else
    {
        variable_maxes = std::vector<double>(track_vars.size(), 3.9);
    }

    // for (unsigned j{0}; j < track_vars.size(); j++) {
    //   variable_maxes[j] = *(rdf.Max(track_vars[j].c_str()));
    // }

    // Need to do this in a loop for N dimensional generality


    int total_events = *(rdf.Count());

    std::vector<std::string> scales = {"LOW", "LOW_MEDIUM", "MEDIUM", "HIGH_MEDIUM", "HIGH"};

    int num_splits{4};
    // Ordered low to high
    std::vector<std::string> filter_strings(num_splits + 1);
    // For the else statement (temporary)
    std::string low_filter, medium_filter, large_filter;

    if (desired_tracks.size() == 1)
    {
        std::vector<double> cuts = prepare_cuts(0, variable_maxes[0], 140);

        std::vector<bool> cut_found(num_splits, false);
        std::vector<int> event_fractions(num_splits, 0);
        for (int i{0}; i < num_splits; i++)
        {
            event_fractions[i] = (i + 1) * (total_events / (num_splits + 1));
        }

        std::vector<int> counts(cuts.size(), 0);
        std::vector<double> interpolations(num_splits, 0);

        // std::string cut_away_low_pt_filter = "";

        for (int k{(int) cuts.size() - 1}; k > -1; k--)
        {
            std::string filter_string = track_vars[0] + " > " + std::to_string(cuts[k]);
            std::cout << "Count at " << filter_string << ": ";

            counts[k] = *(rdf.Filter(filter_string).Count());

            std::cout << counts[k] << "\n";

            bool break_loop{false};
            for (int l{0}; l < num_splits; l++)
            {
                if (counts[k] >= event_fractions[l] && !cut_found[l])
                {
                    if (k == (int) cuts.size() - 1)
                    {
                        std::cout << "Cut intervals need to be smaller."
                                     "Fix in source code\n";
                        exit(0);
                    }

                    cut_found[l] = true;
                    std::cout << l + 1 << "/" << num_splits + 1
                              << "th events "
                                 "scanned...\n";

                    interpolations[l] = interpolate(
                        cuts[k],
                        cuts[k + 1],
                        counts[k],
                        counts[k + 1],
                        event_fractions[l]
                    );

                    // cut_away_low_pt_filter += (track_vars[j] + " < "
                    // + std::to_string(third_interpolation) + " && ");
                    if (l == num_splits - 1)
                    {
                        break_loop = true;
                    }
                }
            }

            if (break_loop)
            {
                break;
            }
        }

        filter_strings[0] += (track_vars[0] + " < " + std::to_string(interpolations[num_splits - 1]) + " && ");

        for (int i{num_splits - 1}; i > 0; i--)
        {
            std::cout << i + 1 << "/" << num_splits + 1 << " events: " << interpolations[i] << "\n";
            filter_strings
                [num_splits
                 - i] += (track_vars[0] + " < " + std::to_string(interpolations[i - 1]) + " && " + track_vars[0] + " > " + std::to_string(interpolations[i]) + " && ");
        }

        std::cout << "Interpolations for splitting:\n";
        std::cout << "1/5 events: " << interpolations[0] << "\n";


        filter_strings[num_splits] += (track_vars[0] + " > " + std::to_string(interpolations[0]) + " && ");
    }
    else if (desired_tracks.size() < 1)
    {
        std::cout << "No desired tracks selected. Exiting program...\n";
        exit(0);
    }
    else
    {
        // Multi-track cut split into thirds.
        std::vector<double> all_values_vector;
        for (unsigned j{0}; j < track_vars.size(); j++)
        {
            std::vector<double> track_data = *(rdf.Take<double>(track_vars[j]));
            all_values_vector.insert(all_values_vector.end(), track_data.begin(), track_data.end());
        }

        double* all_values = &all_values_vector[0];

        int datadim = (int) track_vars.size();
        unsigned initial_nbins = std::pow((2 * datadim), 3);

        TKDTreeBinning* kdBins = new TKDTreeBinning(total_events, datadim, all_values, initial_nbins);
        kdBins->SortBinsByDensity();

        // Need to figure out how to access bins along 3rds and 2/3s of total
        // bins in given axis
        const double* min_edges = kdBins->GetBinsMinEdges();
        const double* max_edges = kdBins->GetBinsMaxEdges();

        for (unsigned i{0}; i < kdBins->GetNBins(); i++)
        {
            std::cout << "x, y, z min for " << i << "th bin: " << min_edges[3 * i] << ", "
                      << min_edges[3 * i + 1] << ", " << min_edges[3 * i + 2] << "\n";

            std::cout << "\nx, y, z max for " << i << "th bin: " << max_edges[3 * i] << ", "
                      << max_edges[3 * i + 1] << ", " << max_edges[3 * i + 2] << "\n";

            // Write bin edges to filters
            std::string* filter_modified;
            if (i < kdBins->GetNBins() / 3)
            {
                filter_modified = &large_filter;
            }
            else if (i > kdBins->GetNBins() / 3 && i <= 2 * kdBins->GetNBins() / 3)
            {
                filter_modified = &medium_filter;
            }
            else
            {
                filter_modified = &low_filter;
            }

            for (unsigned j{0}; j < track_vars.size(); j++)
            {
                *filter_modified += "(" + track_vars[j] + " > " + min_edges[track_vars.size() * i] + " && "
                                    + track_vars[j] + " < " + max_edges[track_vars.size() * j] + " && ";
            }
            filter_modified->erase(filter_modified->size() - 4, filter_modified->size() - 1);
            *filter_modified += ") || ";
        }

        delete kdBins;
    }

    std::cout << "Filter strings from low to high: \n";
    std::vector<ROOT::RDF::RNode> rnodes;
    for (int i{0}; i < num_splits + 1; i++)
    {
        filter_strings[i].erase(filter_strings[i].size() - 4, filter_strings[i].size() - 1);
        std::cout << scales[i] << ": " << filter_strings[i] << "\n";

        rnodes.push_back(rdf.Filter(filter_strings[i]));
        std::cout << "Associated count: " << *(rnodes[i].Count()) << "\n";
    }

    filestem.erase(filestem.size() - 5, filestem.size() - 1);
    std::vector<std::string> file_names(num_splits + 1, "");

    for (int i{0}; i < num_splits + 1; i++)
    {
        file_names[i] = filestem + "_" + scales[i] + "_" + variable_type + "_FOR_";
    }

    for (unsigned i{0}; i < desired_tracks.size(); i++)
    {
        for (int j{0}; j < num_splits + 1; j++)
        {
            file_names[j] += boost::to_upper_copy<std::string>(desired_tracks[i]);
        }
    }

    std::cout << "Snapshotting all scales for " << variable_type << " files:\n";

    for (int i{0}; i < num_splits + 1; i++)
    {
        file_names[i] += ".root";
        std::cout << file_names[i] << "\n";
        rnodes[i].Snapshot(generic_inputs._decay_tree, file_names[i], rdf.GetColumnNames());
    }
}

void cross_check_snapshot_loop(
    input_data generic_inputs,
    tmva_objects tmva_info,
    bool mc_or_data_paths,
    std::vector<std::string> tracks_to_split
)
{
    // Split by kinematic region and snapshot either all the MC or all the
    // data, that is already split by polarity and year

    std::vector<std::string> paths = mc_or_data_paths ? generic_inputs._mc_ntuple_paths
                                                      : generic_inputs._rd_ntuple_paths;

    for (unsigned i{0}; i < paths.size(); i++)
    {
        std::string filestem = paths[i];
        ROOT::RDataFrame rdf(generic_inputs._decay_tree, filestem);
        std::cout << "Splitting file: " << filestem << "\n";

        if (generic_inputs._multidimensional_cuts)
        {
            n_dimensional_split_and_snapshot(generic_inputs, tmva_info, filestem, tracks_to_split, "PT", rdf);

            n_dimensional_split_and_snapshot(generic_inputs, tmva_info, filestem, tracks_to_split, "ETA", rdf);
        }
        else
        {
            for (unsigned j{0}; j < tracks_to_split.size(); j++)
            {
                n_dimensional_split_and_snapshot(generic_inputs, tmva_info, filestem, {tracks_to_split[j]}, "PT", rdf);

                n_dimensional_split_and_snapshot(
                    generic_inputs,
                    tmva_info,
                    filestem,
                    {tracks_to_split[j]},
                    "ETA",
                    rdf
                );
            }
        }
    }
}

void split_snapshotted_data_into_fifths(input_data generic_inputs, tmva_objects tmva_info)
{
    // Bin data that has already been categorised by year and polarity,
    // and had a selection applied, into low, medium and large kaon pt and
    // kaon eta for cross checking later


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

    std::vector<std::string> tracks_to_split = {"p1", "p2", "z1"};

    cross_check_snapshot_loop(generic_inputs, tmva_info, true, tracks_to_split);
    cross_check_snapshot_loop(generic_inputs, tmva_info, false, tracks_to_split);
}

void old_code()
{
    // double pt_third = ((ptmax - ptmin)/3) + ptmin;
    // double pt_two_thirds = 2*((ptmax - ptmin)/3) + ptmin;

    // UInt_t h1bins = std::cbrt(initial_nbins);
    // TH3D* h1 = new TH3D("h1BinTest", "Regular binning", h1bins, 0,
    // kaon_pt_maxes[0], h1bins, 0, kaon_pt_maxes[0], h1bins, 0,
    // kaon_pt_maxes[0]);


    // for (int j = 0; j < total_events; j++) {
    //   h1->Fill(all_values[j], all_values[total_events+j],
    //   all_values[2*total_events+j]);
    // }


    // unsigned nbins = kdBins->GetNBins();
    // unsigned dim = kdBins->GetDim();

    // const Double_t* bins_minimum_edges = kdBins->GetBinsMinEdges();
    // const Double_t* bins_maximum_edges = kdBins->GetBinsMaxEdges();

    // TH2Poly* h2pol = new TH2Poly("h2PolyBinTest", "KDTreeBinning",
    // 0, kaon_pt_maxes[0], 0, kaon_pt_maxes[1]);

    // for (unsigned j{0}; j < nbins; j++) {
    //   unsigned edge_dim = j * dim;
    //   h2pol->AddBin(bins_minimum_edges[edge_dim],
    //   bins_minimum_edges[edge_dim+1], bins_maximum_edges[edge_dim],
    //   bins_maximum_edges[edge_dim+1]);
    // }

    // for (unsigned j{1}; j <= kdBins->GetNBins(); j++) {
    //   h2pol->SetBinContent(j, kdBins->GetBinDensity(j - 1));
    // }

    // std::cout << "Bin with minimum density: "
    // << kdBins->GetBinMinDensity() << "\n";
    // std::cout << "Bin with maximum density: "
    // << kdBins->GetBinMaxDensity() << "\n";

    // TCanvas* c1 = new TCanvas("glc1", "TH2Poly from a kdTree", 0, 0, 600,
    // 800);
    // c1->cd();
    // h2pol->Draw("COLZ L");
    // c1->Update();
    // c1->SaveAs("test_output.C");

    // std::cout << "Third of events, two thirds of events: "
    // << third_events << ", " << two_thirds_events << "\n";

    // std::vector<double> data_points(total_events, 0);
    // for (int j{0}; j < total_events; j++) {
    //   data_points[j] = (double) h2pol->GetBinContent(h2pol->FindBin(
    //   all_values[j], all_values[total_events + j],
    //   all_values[2*total_events + j]));
    // }

    // TGraph2D* data_graph = new TGraph2D(total_events, all_values,
    // &all_values[total_events], &all_values[2*total_events]);
    // data_graph->SetMarkerStyle(20);

    // c1->cd(3);
    // data_graph->Draw("pcol");
    // c1->Update();
    // c1->SaveAs("test_output.C");

    // TH2Poly* h2polrebin = new TH2Poly("h2PolyBinTest", "KDTree binning",
    // kdBins->GetDataMin(0), kdBins->GetDataMax(0), kdBins->GetDataMin(1),
    // kdBins->GetDataMax(1));
    // h2polrebin->SetFloat();

    // //---------------------------------
    // // Sort the bins by their density


    // for (unsigned j{0}; j < kdBins->GetNBins(); j++) {
    //   const Double_t* bins_minimum_edges2 = kdBins->GetBinMinEdges(j);
    //   const Double_t* bins_maximum_edges2 = kdBins->GetBinMaxEdges(j);
    //   h2polrebin->AddBin(bins_minimum_edges2[0], bins_minimum_edges2[1],
    //   bins_maximum_edges2[0], bins_maximum_edges2[1]);
    // }

    // for (unsigned j{1}; j <= kdBins->GetNBins(); j++){
    //   h2polrebin->SetBinContent(j, kdBins->GetBinDensity(j - 1));
    // }

    // std::cout << "Bin with minimum density: "
    // << kdBins->GetBinMinDensity() << "\n";
    // std::cout << "Bin with maximum density: "
    // << kdBins->GetBinMaxDensity() << "\n";

    // // now make a vector with bin number vs position
    // for (int j{0}; j < total_events; j++) {
    //   data_points[j] = (double)h2polrebin->FindBin(all_values[j],
    //   all_values[total_events + j]);
    // }

    // TGraph2D* data_graph2 = new TGraph2D(total_events, all_values,
    // &all_values[total_events], &all_values[2*total_events]);
    // data_graph2->SetMarkerStyle(20);


    // // plot new TH2Poly (ordered one) and TGraph2D
    // // The new TH2Poly has to be same as old one and the TGraph2D should
    // // be similar to the previous one. It is now made using as z value
    // // the bin number

    // TCanvas* c4 = new TCanvas("glc4", "TH2Poly from a kdTree (Ordered)",
    // 50, 50, 800, 800);

    // c4->Divide(2,2);
    // c4->cd(1);
    // h2polrebin->Draw("COLZ L");  // draw as scatter plot

    // c4->cd(2);
    // data_graph2->Draw("pcol");

    // c4->Update();
    // c4->SaveAs("test_output2.C");
}
