#include "collate_ganga_output.h"

void collect_subjobs_and_snapshot(input_data generic_inputs, tmva_objects tmva_info)
{
    // Collect root outputs for all ganga subjobs and
    // combine them for each combination of year and polarity

    for (unsigned i{0}; i < tmva_info._mc_years.size(); i++)
    {
        std::string magup_filestem = generic_inputs._ganga_output_dir
                                     + std::to_string(generic_inputs._magup_job_numbers[i]);
        std::string magdown_filestem = generic_inputs._ganga_output_dir
                                       + std::to_string(generic_inputs._magdown_job_numbers[i]);


        int split_count{0};
        std::string magup_split = magup_filestem + "/" + std::to_string(split_count) + "/output/11296012_"
                                  + tmva_info._mc_years[i] + "_MagUp.root";

        std::string magdown_split = magdown_filestem + "/" + std::to_string(split_count) + "/output/11296012_"
                                    + tmva_info._mc_years[i] + "_MagDown.root";

        std::vector<std::string> all_magup_splits;
        std::vector<std::string> all_magdown_splits;

        while (!gSystem->AccessPathName(magdown_split.c_str()))
        {
            std::cout << "Collecting split: " << magdown_split << "\n";
            all_magdown_splits.push_back(magdown_split);
            split_count++;
            magdown_split = magdown_filestem + "/" + std::to_string(split_count) + "/output/11296012_"
                            + tmva_info._mc_years[i] + "_MagDown.root";
        }

        split_count = 0;

        while (!gSystem->AccessPathName(magup_split.c_str()))
        {
            std::cout << "Collecting split: " << magup_split << "\n";
            all_magup_splits.push_back(magup_split);
            split_count++;
            magup_split = magup_filestem + "/" + std::to_string(split_count) + "/output/11296012_"
                          + tmva_info._mc_years[i] + "_MagUp.root";
        }

        if (all_magup_splits.empty() || all_magdown_splits.empty())
        {
            std::cout << "Split files were not found for both polarities "
                         "(might have been found for one not the other). Exiting...\n";
            exit(0);
        }

        std::string magup_eos_path = generic_inputs._ganga_storage_path + "11296012_" + tmva_info._mc_years[i]
                                     + "_MagUp.root";
        std::string magdown_eos_path = generic_inputs._ganga_storage_path + "11296012_"
                                       + tmva_info._mc_years[i] + "_MagDown.root";

        std::cout << "Snapshotting " << magup_eos_path << " and " << magdown_eos_path << "\n";

        ROOT::RDataFrame magup_rdf(generic_inputs._decay_tree, all_magup_splits);
        magup_rdf.Snapshot(generic_inputs._decay_tree, magup_eos_path, magup_rdf.GetColumnNames());

        std::cout << "Combined MagUp Count: " << *(magup_rdf.Count()) << "\n";

        ROOT::RDataFrame magdown_rdf(generic_inputs._decay_tree, all_magdown_splits);
        magdown_rdf.Snapshot(generic_inputs._decay_tree, magdown_eos_path, magdown_rdf.GetColumnNames());

        std::cout << "Combined MagDown Count: " << *(magdown_rdf.Count()) << "\n";
    }
}
