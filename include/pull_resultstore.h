#ifndef _PULL_RESULTSTORE
#define _PULL_RESULTSTORE

#include "input_data.h"
#include "RooAbsCategory.h"
#include "RooAbsData.h"
#include "RooArgList.h"
#include "RooArgSet.h"
#include "RooCategory.h"
#include "RooDataHist.h"
#include "RooDataSet.h"
#include "RooFitResult.h"
#include "RooMinimizer.h"
#include "RooPlot.h"
#include "RooPrintable.h"
#include "RooRealVar.h"
#include "RooSimultaneous.h"
#include "ROOT/RDataFrame.hxx"
#include "simultaneous_objects.h"
#include "TChain.h"
#include "TFile.h"
#include "TGraph2D.h"
#include "TKey.h"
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
#include <string>

class pull_resultstore
{
private:

    std::vector<double> _b0_acp_values, _bs_acp_values, _b0_pull_means, _bs_pull_means, _b0_pull_variances,
        _bs_pull_variances, _b0_pull_widths, _bs_pull_widths;
    double _b0acp, _bsacp, _b0pm, _bspm, _b0pv, _bspv, _b0pw, _bspw;
    double _b0acpfinal, _bsacpfinal, _b0acpfinalerr, _bsacpfinalerr, _nll, _chi2tot, _pvalue, _edm,
        _b0acppull, _bsacppull;
    int _fitstatus, _dof;

public:

    friend void collate_parallel_results(input_data generic_inputs);
    pull_resultstore();
    pull_resultstore(
        std::string toypull_stats_path,
        input_data generic_inputs,
        int acp_count,
        std::vector<double> acp_values,
        simultaneous_objects* sim_objects,
        int samples,
        shared_parameters* shared_params,
        RooRealVar* observable,
        RooCategory* p3_charge,
        double b0acp_fixed = 0,
        double bsacp_fixed = 0
    );

    void read_pull_trees(std::string toypull_stats_path);
    void write_pull_trees(
        std::string toypull_stats_path,
        input_data generic_inputs,
        int acp_count,
        std::vector<double> acp_values,
        simultaneous_objects* sim_objects,
        int samples,
        shared_parameters* shared_params,
        RooRealVar* observable,
        RooCategory* p3_charge
    );
    void write_single_study(
        std::string toypull_stats_path,
        input_data generic_inputs,
        double b0acp_fixed,
        double bsacp_fixed,
        simultaneous_objects* sim_objects,
        int samples,
        shared_parameters* shared_params,
        RooRealVar* observable,
        RooCategory* p3_charge
    );

    void gen_pull_statistics(
        double b0acp_fixed,
        double bsacp_fixed,
        int save_index,
        int samples,
        std::string canvas_dir,
        input_data generic_inputs,
        RooRealVar* observable,
        simultaneous_objects* sim_objects,
        shared_parameters* shared_params,
        std::vector<TTree*> result_trees,
        int acp_count,
        std::string start_string,
        RooCategory* p3_charge
    );
    void process_sample(
        int iterator,
        int number_of_bins,
        int num_entries,
        RooDataSet* parameter_data,
        std::string acp_b0_name,
        std::string acp_bs_name,
        std::vector<RooFitResult*> fits_kept,
        RooRealVar* observable,
        input_data generic_inputs,
        RooCategory* p3_charge,
        std::vector<RooDataHist*> datasets_kept
    );
    double_vectors pullvec_output();
};

void plot_pull_dists(input_data generic_inputs, double_vectors pull_data);

#endif