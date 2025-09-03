##############################################################################
# (c) Copyright 2021 CERN for the benefit of the LHCb Collaboration           #
#                                                                             #
# This software is distributed under the terms of the GNU General Public      #
# Licence version 3 (GPL Version 3), copied verbatim in the file "COPYING".   #
#                                                                             #
# In applying this licence, CERN does not waive the privileges and immunities #
# granted to it by virtue of its status as an Intergovernmental Organization  #
# or submit itself to any jurisdiction.                                       #
###############################################################################

import os
import sys

## START OF CONFIG

# Read comments and check vars at least until the end of config section

# List of input ROOT files with MC ntuples. Format:
#   (inputfile, outputfile, dataset)
# outputfile should be without the ".root" extension
# (it will be appended by the variable names when writing friend trees)
input_dir = "/eos/lhcb/user/j/jhorswil/B2DD_data/modified_root_files/split_mc_rd_data/"
output_dir = input_dir
year_index = int(sys.argv[1])
polarity_index = int(sys.argv[2])
mc_or_data_index = int(sys.argv[3])

year_list = ["2011", "2012", "2015", "2016", "2017", "2018"]
polarities_list = ["MagUp", "MagDown"]
mc_or_data_list = ["MC", "RD"]

polarity = polarities_list[polarity_index]
mc_or_data = mc_or_data_list[mc_or_data_index]
year = year_list[year_index]
# Number of tracks variable, this should correspond to the number of "Best tracks", not "Long tracks"!
ntrvar = "nTracks"

if year_index > len(year_list) - 1:
    print("Wrong year index chosen. Exiting...\n")
    sys.exit()

if polarity_index > 1:
    print("Wrong polarity index chosen. Exiting...\n")

if mc_or_data_index > 1:
    print("Wrong MC or data index chosen. Exiting...\n")

input_file_chosen = (
    input_dir + "B2DD_" + polarity + "_" + mc_or_data + "_" + year + "_OutputFile"
)
output_file_chosen = (
    output_dir + "B2DD_" + polarity + "_" + mc_or_data + "_" + year + "_pidgen2"
)
dataset_chosen = polarity + "_" + year


files = [
    (input_file_chosen + ".root", output_file_chosen, dataset_chosen),
]

print("Inputs:\n")
print(files)
print("\n")

# Name of the input tree
# Could also include ROOT directory, e.g. "Dir/Tree"
input_tree = "TupleB02DsD_Ds2kkpi_D2kpipi/DecayTree"
# Postfixes of the Pt, Eta and Ntracks variables (ntuple variable name the particle name part)
# e.g. if the ntuple contains "pi_PT" for the particle "pi", it should be just "PT"
ptvar = "PT"
etavar = "ETA"
pvar = None
## Could also use P variable instead of eta
# etavar = None
# pvar   = "P"


seed = 10000  # initial random seed for resampling
friend = False  # If True, write friend trees with resampled PID instead of copying the whole tree

scale = (
    1,
    1,
    1.15,
)  # List of scale factors for each dimension of input data, to increase track multiplicity by 15%

# List of (kernel, seeds) combinations for raw template smearing
kernels = [
    ("default", [0, 1, 2, 3]),  # Default kernel width, no template sampling
    # and three "bootstrapped" templates with seeds 1..3
    ("syst1", [0]),  # Wider "syst1" kernel, no template sampling
    (
        (2, 2, 2, 2),
        [0],
    )  # Narrower kernel with custom widths (2,2,2,2) bins in PID,Pt,Eta,Ntracks
    # (will appear as "kern2" in ntuple), no template sampling
]

# Configuration dictionary for resampling, in the form {particle_name}:{pidvars}
# For each {particle_name}, {pidvars} is a dictionary in the form {ntuple_variable}:({sample}, {PID_var}, {kernels}),
#   where
#     {ntuple_variable} is the name of the corresponding ntuple PID variable without the particle name part
#                       (e.g. for "pi_PIDK" branch of particle "pi" it should be just "PIDK");
#     {sample} is the name of the calibration sample
#     {PID_var} is the string describing the PID variable template.
#     {kernels} is the list of kernels for template smearing (see example above)
#
# Run pidgen2.list_variables to get the full list of PID variables
# Run pidgen2.list_samples to get the full list of calibration samples
if year == "2011" or year == "2012":
    calib_stem = "MC12TuneV3"
else:
    calib_stem = "MC15TuneV1"

config = {
    "p1": {
        "ProbNNK": ("K_Dstar2Dpi", calib_stem + "_ProbNNK", kernels),
        "ProbNNpi": ("K_Dstar2Dpi", calib_stem + "_ProbNNpi", kernels),
        "ProbNNp": ("K_Dstar2Dpi", calib_stem + "_ProbNNp", kernels),
        "pidk": ("K_Dstar2Dpi", "CombDLLK", kernels),
        "pidp": ("K_Dstar2Dpi", "CombDLLp", kernels),
    },
    "p2": {
        "ProbNNK": ("K_Dstar2Dpi", calib_stem + "_ProbNNK", kernels),
        "ProbNNpi": ("K_Dstar2Dpi", calib_stem + "_ProbNNpi", kernels),
        "ProbNNp": ("K_Dstar2Dpi", calib_stem + "_ProbNNp", kernels),
        "pidk": ("K_Dstar2Dpi", "CombDLLK", kernels),
        "pidp": ("K_Dstar2Dpi", "CombDLLp", kernels),
    },
    "p3": {
        "ProbNNK": ("pi_Dstar2Dpi", calib_stem + "_ProbNNK", kernels),
        "ProbNNpi": ("pi_Dstar2Dpi", calib_stem + "_ProbNNpi", kernels),
        "ProbNNp": ("pi_Dstar2Dpi", calib_stem + "_ProbNNp", kernels),
        "pidk": ("pi_Dstar2Dpi", "CombDLLK", kernels),
        "pidp": ("pi_Dstar2Dpi", "CombDLLp", kernels),
    },
    "z1": {
        "ProbNNK": ("K_Dstar2Dpi", calib_stem + "_ProbNNK", kernels),
        "ProbNNpi": ("K_Dstar2Dpi", calib_stem + "_ProbNNpi", kernels),
        "ProbNNp": ("K_Dstar2Dpi", calib_stem + "_ProbNNp", kernels),
        "pidk": ("K_Dstar2Dpi", "CombDLLK", kernels),
        "pidp": ("K_Dstar2Dpi", "CombDLLp", kernels),
    },
    "z2": {
        "ProbNNK": ("pi_Dstar2Dpi", calib_stem + "_ProbNNK", kernels),
        "ProbNNpi": ("pi_Dstar2Dpi", calib_stem + "_ProbNNpi", kernels),
        "ProbNNp": ("pi_Dstar2Dpi", calib_stem + "_ProbNNp", kernels),
        "pidk": ("pi_Dstar2Dpi", "CombDLLK", kernels),
        "pidp": ("pi_Dstar2Dpi", "CombDLLp", kernels),
    },
    "z3": {
        "ProbNNK": ("pi_Dstar2Dpi", calib_stem + "_ProbNNK", kernels),
        "ProbNNpi": ("pi_Dstar2Dpi", calib_stem + "_ProbNNpi", kernels),
        "ProbNNp": ("pi_Dstar2Dpi", calib_stem + "_ProbNNp", kernels),
        "pidk": ("pi_Dstar2Dpi", "CombDLLK", kernels),
        "pidp": ("pi_Dstar2Dpi", "CombDLLp", kernels),
    },
}


## END OF CONFIG

output_tree = input_tree.split("/")[-1]
treename = input_tree

from pidgen2.resample import resample

varseed = seed

for input_file, output_file, dataset in files:
    input_location = f"{input_file}:{input_tree}"

    for track, subst in config.items():
        for var, (sample, calibvar, kernel_list) in subst.items():
            # Create the list of input branches, depending on whether Eta or P variable is available
            if pvar is None:
                branches = f"{track}_{ptvar}:{track}_{etavar}:{ntrvar}"
                eta_from_p = False
            else:
                branches = f"{track}_{ptvar}:{track}_{pvar}:{ntrvar}"
                eta_from_p = True

            if friend:
                output_root_file = f"{output_file}_{track}_{var}.root"
            else:
                output_root_file = f"{output_file}.root"

            varseed += 1  # Increment random seed to make sure all resampled variables are independent

            # Run resampling of a single variable in a single file
            resample(
                input=input_location,  # Input tuple
                sample=sample,  # Calibration sample (e.g. "pi_Dstar2Dpi")
                dataset=dataset,  # Dataset (e.g. "MagUp_2016")
                variable=calibvar,  # Calibration variable (e.g. "MC15TuneV1_ProbNNK")
                branches=branches,  # List of resampling branches (typically, corresponding to Pt, Eta and Ntracks, e.g. "pt:eta:ntr")
                output=output_root_file,  # Output ROOT file name
                outtree=output_tree,  # Output tree name
                plot=True,  # If template needs to be created from scratch, produce control plots
                pidgen=f"{track}_{var}_pidgen",  # Name of the resampled PID branch
                stat=f"{track}_{var}_pidstat",  # Name of output branch with calibration statistics for each resampled event
                resampling_seed=varseed,  # Random seed for resampling
                kernels=kernel_list,  # List of kernels and template seeds
                verbose=True,  # Print debugging information
                eta_from_p=eta_from_p,  # If eta needs to be calculated from p and pt
                friend=friend,  # If True, write output to friend trees
                nan=-1000.0,  # Numerical value to substitute NaN, for regions w/o calibration data
                scale=scale,  # Scale factors for input data
                local_storage="./templates/",  # Directory for local template storage, used when the template is not available in
                # the global storage on EOS.
            )

            if not friend:
                # All subsequent calls use output file as input
                input_location = f"{output_root_file}:{output_tree}"
