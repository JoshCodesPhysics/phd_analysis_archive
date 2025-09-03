###############################################################################
# (c) Copyright 2021 CERN for the benefit of the LHCb Collaboration           #
#                                                                             #
# This software is distributed under the terms of the GNU General Public      #
# Licence version 3 (GPL Version 3), copied verbatim in the file "COPYING".   #
#                                                                             #
# In applying this licence, CERN does not waive the privileges and immunities #
# granted to it by virtue of its status as an Intergovernmental Organization  #
# or submit itself to any jurisdiction.                                       #
###############################################################################
from __future__ import print_function

import os
import sys

## START OF CONFIG
# Read comments and check vars
# at least until end of config section

# List of input ROOT files with MC ntuples. Format:
#   (inputfile, outputfile, dataset)

input_dir = "/eos/lhcb/user/j/jhorswil/B2DD_data/modified_root_files/split_mc_rd_data/"
output_dir = input_dir
year_index = int(sys.argv[1])
polarity_index = int(sys.argv[2])
mc_or_data_index = int(sys.argv[3])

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

# Number of tracks variable, this should correspond to the number of "Best tracks", not "Long tracks"!
ntrvar = "nTracks"

input_file_chosen = (
    input_dir + "B2DD_" + polarity + "_" + mc_or_data + "_" + year + "_OutputFile.root"
)
output_file_chosen = (
    output_dir + "B2DD_" + polarity + "_" + mc_or_data + "_" + year + "_pidcorr.root"
)
dataset_chosen = polarity + "_" + year


files = [
    (input_file_chosen, output_file_chosen, dataset_chosen),
]

print("Inputs:\n")
print(files)

input_tree = "TupleB02DsD_Ds2kkpi_D2kpipi/DecayTree"
# Postfixes of the Pt, Eta and Ntracks variables (ntuple variable name the particle name part)
# e.g. if the ntuple contains "pi_PT" for the particle "pi", it should be just "PT"
ptvar = "PT"
etavar = "ETA"
pvar = "P"

if year == "2011" or year == "2012":
    kaon_config = "K_CombDLLK"
    pion_config = "pi_CombDLLK"
    simversion = "sim09"
else:
    kaon_config = "K_CombDLLK_Brunel"
    pion_config = "pi_CombDLLK_Brunel"
    simversion = "run2"

ntrvar = "nTracks"  # This should correspond to the number of "Best tracks", not "Long tracks"!

# Dictionary of tracks with their PID variables, in the form {branch name}:{pidvars}
# For each track branch name, {pidvars} is a dictionary in the form {ntuple variable}:{pid config},
#   where
#     {ntuple variable} is the name of the corresponding ntuple PID variable without branch name,
#   and
#     {pid_config} is the string describing the PID configuration.
# Run PIDCorr.py without arguments to get the full list of PID configs
tracks = {
    "p1": {
        #        "V2ProbNNK": "K_V2ProbNNK",
        #        "V2ProbNNpi": "K_V2ProbNNpi",
        #       "V2ProbNNp": "K_V2ProbNNp",
        #        "V3ProbNNK": "K_V3ProbNNK",
        #        "V3ProbNNpi": "K_V3ProbNNpi",
        #        "V3ProbNNp": "K_V3ProbNNp",
        "PIDK": kaon_config,
        #        "pidp": "K_CombDLLp_Brunel",
    },
    "p2": {
        #        "V2ProbNNK": "K_V2ProbNNK",
        #        "V2ProbNNpi": "K_V2ProbNNpi",
        #        "V2ProbNNp": "K_V2ProbNNp",
        #        "V3ProbNNK": "K_V3ProbNNK",
        #        "V3ProbNNpi": "K_V3ProbNNpi",
        #        "V3ProbNNp": "K_V3ProbNNp",
        "PIDK": kaon_config,
        #        "pidp": "K_CombDLLp_Brunel",
    },
    "p3": {
        #        "V2ProbNNK": "pi_V2ProbNNK",
        #        "V2ProbNNpi": "pi_V2ProbNNpi",
        #        "V2ProbNNp": "pi_V2ProbNNp",
        #        "V3ProbNNK": "pi_V3ProbNNK",
        #        "V3ProbNNpi": "pi_V3ProbNNpi",
        #        "V3ProbNNp": "pi_V3ProbNNp",
        "PIDK": pion_config,
        #        "pidp": "pi_CombDLLp_Brunel",
    },
    "z1": {
        #        "V2ProbNNK": "K_V2ProbNNK",
        #        "V2ProbNNpi": "K_V2ProbNNpi",
        #        "V2ProbNNp": "K_V2ProbNNp",
        #        "V3ProbNNK": "K_V3ProbNNK",
        #        "V3ProbNNpi": "K_V3ProbNNpi",
        #        "V3ProbNNp": "K_V3ProbNNp",
        "PIDK": kaon_config,
        #        "pidp": "K_CombDLLp_Brunel",
    },
    "z2": {
        #        "V2ProbNNK": "pi_V2ProbNNK",
        #        "V2ProbNNpi": "pi_V2ProbNNpi",
        #        "V2ProbNNp": "pi_V2ProbNNp",
        #        "V3ProbNNK": "pi_V3ProbNNK",
        #        "V3ProbNNpi": "pi_V3ProbNNpi",
        #        "V3ProbNNp": "pi_V3ProbNNp",
        "PIDK": pion_config,
        #        "pidp": "pi_CombDLLp_Brunel",
    },
    "z3": {
        #        "V2ProbNNK": "pi_V2ProbNNK",
        #        "V2ProbNNpi": "pi_V2ProbNNpi",
        #        "V2ProbNNp": "pi_V2ProbNNp",
        #        "V3ProbNNK": "pi_V3ProbNNK",
        #        "V3ProbNNpi": "pi_V3ProbNNpi",
        #        "V3ProbNNp": "pi_V3ProbNNp",
        "PIDK": pion_config,
        #        "pidp": "pi_CombDLLp_Brunel",
    },
}

# IF ON LXPLUS: if /tmp exists and is accessible, use for faster processing
# IF NOT: use /tmp if you have enough RAM
# temp_folder = '/tmp'
# ELSE: use current folder
temp_folder = "."

## END OF CONFIG

# make sure we don't overwrite local files and prefix them with random strings
import string
import random

rand_string = "".join(
    random.choice(string.ascii_uppercase + string.digits) for _ in range(10)
)  # get 10 random chars for temp_file prefix

temp_file_prefix = (
    temp_folder + "/" + rand_string
)  # prefix temp files with folder and unique ID

output_tree = input_tree.split("/")[-1]
treename = input_tree

for input_file, output_file, dataset in files:
    tmpinfile = input_file
    tmpoutfile = "%s_tmp1.root" % temp_file_prefix
    for track, subst in tracks.items():
        for var, config in subst.items():
            command = "python $PIDPERFSCRIPTSROOT/scripts/python/PIDGenUser/PIDCorr.py"
            command += " -m %s_%s" % (track, ptvar)
            if etavar:
                command += " -e %s_%s" % (track, etavar)
            elif pvar:
                command += " -q %s_%s" % (track, pvar)
            else:
                print("Specify either ETA or P branch name per track")
                sys.exit(1)
            command += " -n %s" % ntrvar
            command += " -t %s" % treename
            command += " -p %s_%s_corr" % (track, var)
            command += " -s %s_%s" % (track, var)
            command += " -c %s" % config
            command += " -d %s" % dataset
            command += " -i %s" % tmpinfile
            command += " -o %s" % tmpoutfile
            command += " -S %s" % simversion

            treename = output_tree
            tmpinfile = tmpoutfile
            if "tmp1" in tmpoutfile:
                tmpoutfile = tmpoutfile.replace("tmp1", "tmp2")
            else:
                tmpoutfile = tmpoutfile.replace("tmp2", "tmp1")

            print(command)
            os.system(command)

    if "root://" in output_file:
        print("xrdcp %s %s" % (tmpinfile, output_file))
        os.system("xrdcp %s %s" % (tmpinfile, output_file))
    else:
        print("mv %s %s" % (tmpinfile, output_file))
        os.system("mv %s %s" % (tmpinfile, output_file))
