#include "meson_models.h"
#include "read_config.h"
#include "ROOT/RDataFrame.hxx"
#include "ShapeProvider.h"
#include "TChain.h"
#include "TFile.h"
#include "TMVA/TMVAGui.h"
#include "TMVA/Tools.h"
#include "TObjString.h"
#include "TROOT.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"

#include <algorithm>
#include <boost/algorithm/string/replace.hpp>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <sstream>
#include <string>

int main(int argc, char** argv)
{
    // operation_option = 0: Model generation, fitting and plotting
    // functions

    // operation_option = 1: MVA training

    // operation_option = 2: MVA application, snapshot and plotting
    // functions

    // operation_option = 3: CPV fitting (simultaneously and individually)
    // with model generation, fitting and plotting functions included

    // operation_option = 4: Toy study using CPV simultaneous model to
    // generate parameter distributions and compare to errors.

    // operation_option = 5: Record and plot pull statistics for N fixed
    // starting values of Araw(B0(s)) generating 2^N different toy studies.
    // Exception: if parallel processing is enabled, number of studies may
    // vary depending on command line inputs.

    // operation_option = 6:  After running a parallel calculation of many
    // singular toy studies, collate the results into a singular root file
    // and plot the resulting pull statistics planes. Make sure the
    // parallel_toy_outputs directory contains ONLY the result output files
    // when running this function.

    // operation_option = 7: Generating N seeds to create N charge-blinded
    // p3_ID branches to test if there is a bias to the measurement (if
    // charge is distributed approximately 50/50 then Araw average should
    // = 0).

    // operation_option = 8: Apply Sweights to pdf fit to real data

    if (argc < 2)
    {
        std::cout << "\nPlease provide an int argument on the command line"
                     " to indicate the operation option.\n";
        exit(0);
    }

    std::string selection_input = "/afs/cern.ch/work/j/jhorswil/"
                                  "BDD_analysis/jhorswil_gitlab/input_output/config_files/"
                                  "general_config.txt";

    int operation_option = std::stoi(argv[1]);
    double b0bsacp_fixed[2];
    // ########## PARALLEL PROCESSING INSTRUCTIONS ###########
    // If entering fixed b0_acp,bs_acp into htcondor arguments, enter as
    // integers e.g ./b_selection 5 -15 15 -> b0acp, bsacp = (-0.15, 0.15)
    // where 5 is the pull statistics option int. For arrays of ints,
    // Do:
    // ./condorforEach /path/to/run_bselection.sh 5 ::: `seq -15 3 15` :::
    // `seq -15 3 15`
    // for running (((0.15 - -0.15)/0.03) + 1)^2 point calculation jobs at
    // once for araw(b0/bs) = [-0.15, 0.15].
    // Also ensure parallel_study is true in the config file
    if (argc > 2)
    {
        b0bsacp_fixed[0] = std::stod(argv[2]) / 100.0;
        b0bsacp_fixed[1] = std::stod(argv[3]) / 100;
    }
    selection_master(selection_input, operation_option, b0bsacp_fixed);
}