#ifndef _INPUT_DATA_HEADER
#define _INPUT_DATA_HEADER

#include <boost/algorithm/string/classification.hpp>
#include <boost/algorithm/string/split.hpp>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

typedef std::vector<std::vector<double>> double_vectors;

struct input_data
{
    std::string_view _rd_path = "";
    std::string_view _mc_path = "";
    std::string_view _decay_tree = "";
    std::string _mva_var_path = "";
    std::string _plot_dir = "";
    std::string _output_rootfile_dir = "";
    std::string _sim_background = "";
    std::string _cut_string = "";
    std::string _pidgen_tree = "";
    std::string _pidgen_suffix = "";
    std::string _pidcorr_suffix = "";
    std::string _mc_path_year_polarity = "";
    std::string _rd_path_year_polarity = "";
    std::vector<std::string> _pidgen_tracks = {};
    std::vector<std::string> _pidgen_track_pidcuts = {};
    std::vector<std::string> _pidgen_years = {};
    std::vector<std::string> _pidgen_stripping_lines = {};
    std::vector<int> _pidgen_data_counts = {};
    std::vector<std::string> _mc_ntuple_paths = {};
    std::vector<std::string> _rd_ntuple_paths = {};
    std::vector<std::string> _observable_strings = {};
    bool _mc_or_rd = false;
    bool _b0_or_bs_signal = false;
    bool _fit_d_or_b = false;
    bool _plot_mc_and_data = false;
    bool _plot_method = false;
    bool _parallel_study = false;
    int _verbose_print = 0;
    double _peak_min = 0;
    double _peak_max = 0;
    int _nbins_seeded = 0;
    double_vectors _parameter_values = {};
    bool _blinded_acp_study = false;
    bool _snap_sweights = false;
    bool _add_ntracks = false;
    int _selection_scan_option = 0;
    int _data_collection_option = 0;
    bool _multidimensional_cuts = false;
    std::string _kpi_asymmetry_output_dir = "";
    bool _cross_check = false;
    std::string _pidcalib_output = "";
    std::string _ganga_storage_path;
    std::string _ganga_output_dir;
    std::vector<int> _magup_job_numbers;
    std::vector<int> _magdown_job_numbers;
    bool _gbr_kpi_asym{false};
    bool _gbr_reweighted{false};
    int _alternative_kpi{0};
    bool _skip_residuals{false};
    bool _default_skip_residuals{false};
    std::string _lzero_efficiency_dir{""};
    std::map<std::string, double> _luminosities = {
        {"2011", 1.0},
        {"2012", 2.0},
        {"2015", 0.3},
        {"2016", 1.6},
        {"2017", 1.7},
        {"2018", 2.1},
        {"2011, 2012", 3.0},
        {"2015, 2016", 1.9},
        {"2017, 2018", 3.8}
    };

    input_data();
    input_data(
        std::string_view rd_path,
        std::string_view mc_path,
        std::string_view decay_tree,
        std::string mva_var_path,
        std::string plot_dir,
        std::string output_rootfile_dir,
        std::string sim_background,
        std::string cut_string,
        std::vector<std::string> observable_strings,
        bool mc_or_rd,
        bool b0_or_bs_signal,
        bool fit_d_or_b,
        bool plot_mc_and_data,
        bool parallel_study,
        int verbose_print,
        double peak_min,
        double peak_max,
        int nbins_seeded,
        double_vectors parameter_values,
        bool plot_method,
        std::string pidgen_tree,
        std::string pidgen_suffix,
        std::vector<std::string> pidgen_tracks,
        std::vector<std::string> pidgen_years,
        std::vector<std::string> pidgen_stripping_lines,
        std::vector<int> pidgen_data_counts,
        std::string mc_path_year_polarity,
        std::string rd_path_year_polarity,
        std::vector<std::string> pidgen_track_pidcuts,
        std::string pidcorr_suffix,
        bool blinded_acp_study,
        bool snap_sweights,
        bool add_ntracks,
        int selection_scan_option,
        int data_collection_option,
        bool multidimensional_cuts,
        std::string kpi_asymmetry_output_dir,
        bool cross_check,
        std::string pidcalib_output,
        std::string ganga_storage_path,
        std::string ganga_output_dir,
        std::vector<int> magup_job_numbers,
        std::vector<int> magdown_job_numbers,
        bool gbr_kpi_asym,
        bool gbr_reweighted,
        int alternative_kpi,
        bool skip_residuals,
        std::string lzero_efficiency_dir,
	bool default_skip_residuals
    );

    ~input_data()
    {
    }

    std::string_view get_path(bool path_or_tree, bool mc_or_rd = false);
    std::string get_mva_var_path();
    std::string get_plot_directory();
    std::string get_output_rootfile_directory();
    std::string get_sim_background();
    std::string get_cut_string();
    std::vector<std::string> get_observable_strings();
    bool get_mc_or_rd();
    bool get_b0_or_bs();
    bool get_fit_d_or_b();
    bool get_plot_mc_and_data();
    int get_verbose_print();
    double get_peak_minmax(bool min_or_max);
    int get_nbins_seeded();
    double_vectors get_parameter_values();
    bool get_plot_method();
    bool get_parallel_study();
    std::vector<std::string> get_paths(bool mc_or_rd);
    void set_cut_string(std::string cut_string);
    void set_path(bool path_or_tree, bool mc_or_rd, std::string_view path);
    void set_mc_or_rd(bool mc_or_rd);
    void set_plot_directory(std::string plot_dir);
    void set_b0_or_bs(bool b0_or_bs);
    void print_data();
};

#endif
