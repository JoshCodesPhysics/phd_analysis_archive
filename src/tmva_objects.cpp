#include "tmva_objects.h"

tmva_objects::tmva_objects(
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
)
{
    _cut_start = cut_start;
    _cut_stop = cut_stop;
    _number_of_cuts = number_of_cuts;
    _output_path = output_path;
    _weights_file = weights_file;
    _columns_for_snapshot = columns_for_snapshot;
    _cut_info = cut_info;
    _plot_observable = plot_observable;
    _yield_plot_booleans = yield_plot_booleans;
    _particle_id = particle_id;
    _id_branch = id_branch;
    _new_cb_branches = new_cb_branches;
    _truth_id_selection = truth_id_selection;
    _kaon_pidk_minmax = kaon_pidk_minmax;
    _pion_pidk_minmax = pion_pidk_minmax;
    _mva_name = mva_name;
    _real_charge_branch = real_charge_branch;
    _specific_years = specific_years;
    _specific_polarities = specific_polarities;
    _mc_years = mc_years;
    _optimal_mva_req = optimal_mva_req;
    _mass_dtf_ipchi2_req = mass_dtf_ipchi2_req;
    _optimal_pidk_req = optimal_pidk_req;
    _trigger_req = trigger_req;
    _b0_bkg_req = b0_bkg_req;
    _include_pidk_req = include_pidk_req;
    _preselection_only = preselection_only;
    _trained_classifiers = trained_classifiers;
    _indiv_track_req = -1;
}
