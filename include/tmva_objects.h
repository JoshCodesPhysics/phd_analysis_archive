#ifndef _TMVA_OBJECTS
#define _TMVA_OBJECTS

#include "TChain.h"
#include "TFile.h"
#include "TObjString.h"
#include "TROOT.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"

#include <algorithm>
#include <boost/algorithm/string/replace.hpp>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <string>

struct tmva_objects
{
    double _cut_start = 0;
    double _cut_stop = 0;
    int _number_of_cuts = 0;
    std::string _output_path = "";
    std::string _weights_file = "";
    std::vector<std::string> _columns_for_snapshot = {};
    std::vector<std::string> _cut_info = {};
    bool _plot_observable = false;
    std::vector<bool> _yield_plot_booleans = {};
    int _particle_id = 0;
    int _new_cb_branches = 0;
    std::string _id_branch = "";
    std::string _truth_id_selection = "";
    std::string _pidk_selection = "";
    std::vector<double> _kaon_pidk_minmax = {};
    std::vector<double> _pion_pidk_minmax = {};
    std::string _mva_name = "";
    std::string _real_charge_branch = "";
    std::vector<std::string> _specific_years = {};
    std::vector<std::string> _specific_polarities = {};
    std::vector<std::string> _mc_years = {};
    std::string _optimal_mva_req{""};
    std::string _mass_dtf_ipchi2_req{""};
    std::string _optimal_pidk_req{""};
    std::string _trigger_req{""};
    std::string _b0_bkg_req{""};
    bool _include_pidk_req{true};
    bool _preselection_only{false};
    std::vector<std::string> _trained_classifiers = {};
    int _indiv_track_req{-1};

    tmva_objects(
        double cut_start,
        double cut_stop,
        int number_of_cuts,
        std::string output_path,
        std::string weights_file,
        std::vector<std::string> columns_for_snapshot,
        std::vector<std::string> cut_info,
        bool plot_observable,
        std::vector<bool> yield_plot_booleans,
        int particle_id,
        int new_cb_branches,
        const std::string& id_branch,
        std::string truth_id_selection,
        std::vector<double> kaon_pidk_minmax,
        std::vector<double> pion_pidk_minmax,
        std::string mva_name,
        std::string real_charge_branch,
        std::vector<std::string> specific_years,
        std::vector<std::string> specific_polarities,
        std::vector<std::string> mc_years,
        std::string optimal_mva_req,
        std::string mass_dtf_ipchi2_req,
        std::string optimal_pidk_req,
        std::string trigger_req,
        std::string b0_bkg_req,
        bool include_pidk_req,
        bool preselection_only,
        std::vector<std::string> trained_classifiers
    );
};

#endif