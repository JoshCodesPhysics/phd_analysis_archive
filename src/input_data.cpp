#include "input_data.h"

// Add in variables

input_data::input_data()
{
    // Default constructor for input data object

    _rd_path = "/eos/lhcb/user/j/jhorswil/B2DD_data/B2DD_runII.root";
    _mc_path = "/eos/lhcb/user/j/jhorswil/B2DD_data/B2DD_runII_MC.root";
    _decay_tree = "TupleB02DsD_Ds2kkpi_D2kpipi/DecayTree";
    _mva_var_path = "/afs/cern.ch/work/j/jhorswil/BDD_analysis/"
                    "jhorswil_gitlab/input_output/b_selection/input_files/"
                    "read_variables_b_select.txt";
    _plot_dir = "/afs/cern.ch/work/j/jhorswil/BDD_analysis/"
                "jhorswil_gitlab/saved_plots/";
    _output_rootfile_dir = "/afs/cern.ch/work/j/jhorswil/BDD_analysis/"
                           "jhorswil_gitlab/input_output/b_selection/output_files/"
                           "root_files/";
    _pidgen_years = {"2016", "2017", "2018"};
    _pidgen_stripping_lines = {"s28r1", "s29r2", "s34"};
    _pidgen_data_counts = {10, 9, 8};
    _pidgen_track_pidcuts = {"_PIDK>4", "_PIDK>4", "_PIDK<4", "_PIDK>4", "_PIDK<4", "_PIDK<4"};
    _mc_path_year_polarity = "/eos/lhcb/user/t/tevans/B2DD/mc/";
    _rd_path_year_polarity = "/eos/lhcb/user/t/tevans/B2DD/data/";
    _pidgen_tree = "DecayTree";
    _pidgen_suffix = "_pidk_pidgen_default";
    _pidcorr_suffix = "_pidk_corr";
    _pidgen_tracks = {"p1", "p2", "p3", "z1", "z2", "z3"};
    _sim_background = "B0_BKGCAT==0";
    _cut_string = "true";
    _observable_strings = {"B0_DTF_M_Bc", "m", "m_{D_{s}D_{m}}", "MeV/c^{2}", "150", "5150", "5450", "50000"};
    _mc_or_rd = false;
    _b0_or_bs_signal = true;
    _plot_mc_and_data = false;
    _plot_method = true;
    _parallel_study = false;
    _verbose_print = 1;
    _peak_min = 5210;
    _peak_max = 5340;
    _nbins_seeded = 50;
    double_vectors parameter_values = {
        {-0.1, 0.1},
        {-0.05, -0.2, 0.2},
        {1e5, 1e6, 1e5, 1e6},
        {6.5, 5, 21},
        {1984, 1944, 1994},
        {7.5, 5, 21},
        {1980, 1944, 1994}
    };
}

input_data::input_data(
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
)
{
    // Parameterised constructor for input data object

    _rd_path = rd_path;
    _mc_path = mc_path;
    _decay_tree = decay_tree;
    _mva_var_path = mva_var_path;
    _plot_dir = plot_dir;
    _output_rootfile_dir = output_rootfile_dir;
    _sim_background = sim_background;
    _cut_string = cut_string;
    _observable_strings = observable_strings;
    _mc_or_rd = mc_or_rd;
    _b0_or_bs_signal = b0_or_bs_signal;
    _plot_mc_and_data = plot_mc_and_data;
    _fit_d_or_b = fit_d_or_b;
    _verbose_print = verbose_print;
    _parameter_values = parameter_values;
    _peak_min = peak_min;
    _peak_max = peak_max;
    _nbins_seeded = nbins_seeded;
    _plot_method = plot_method;
    _parallel_study = parallel_study;
    _pidgen_tree = pidgen_tree;
    _pidgen_suffix = pidgen_suffix;
    _pidgen_tracks = pidgen_tracks;
    _pidgen_years = pidgen_years;
    _pidgen_stripping_lines = pidgen_stripping_lines;
    _pidgen_data_counts = pidgen_data_counts;
    _mc_path_year_polarity = mc_path_year_polarity;
    _rd_path_year_polarity = rd_path_year_polarity;
    _pidgen_track_pidcuts = pidgen_track_pidcuts;
    _pidcorr_suffix = pidcorr_suffix;
    _blinded_acp_study = blinded_acp_study;
    _snap_sweights = snap_sweights;
    _add_ntracks = add_ntracks;
    _selection_scan_option = selection_scan_option;
    _data_collection_option = data_collection_option;
    _multidimensional_cuts = multidimensional_cuts;
    _kpi_asymmetry_output_dir = kpi_asymmetry_output_dir;
    _cross_check = cross_check;
    _pidcalib_output = pidcalib_output;
    _ganga_storage_path = ganga_storage_path;
    _ganga_output_dir = ganga_output_dir;
    _magup_job_numbers = magup_job_numbers;
    _magdown_job_numbers = magdown_job_numbers;
    _gbr_kpi_asym = gbr_kpi_asym;
    _gbr_reweighted = gbr_reweighted;
    _alternative_kpi = alternative_kpi;
    _skip_residuals = skip_residuals;
    _default_skip_residuals = default_skip_residuals;
    _lzero_efficiency_dir = lzero_efficiency_dir;
    _luminosities = {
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
}

std::string_view input_data::get_path(bool path_or_tree, bool mc_or_rd)
{
    if (path_or_tree)
    {
        return mc_or_rd ? _mc_path : _rd_path;
    }
    else
    {
        return _decay_tree;
    }
}

std::string input_data::get_mva_var_path()
{
    return _mva_var_path;
}

std::string input_data::get_plot_directory()
{
    return _plot_dir;
}

std::string input_data::get_output_rootfile_directory()
{
    return _output_rootfile_dir;
}

std::string input_data::get_sim_background()
{
    return _sim_background;
}

std::string input_data::get_cut_string()
{
    return _cut_string;
}

std::vector<std::string> input_data::get_observable_strings()
{
    return _observable_strings;
}

bool input_data::get_mc_or_rd()
{
    return _mc_or_rd;
}

bool input_data::get_b0_or_bs()
{
    return _b0_or_bs_signal;
}

bool input_data::get_fit_d_or_b()
{
    return _fit_d_or_b;
}

bool input_data::get_plot_mc_and_data()
{
    return _plot_mc_and_data;
}

int input_data::get_verbose_print()
{
    return _verbose_print;
}

double input_data::get_peak_minmax(bool min_or_max)
{
    return min_or_max ? _peak_min : _peak_max;
}

int input_data::get_nbins_seeded()
{
    return _nbins_seeded;
}

double_vectors input_data::get_parameter_values()
{
    return _parameter_values;
}

bool input_data::get_plot_method()
{
    return _plot_method;
}

bool input_data::get_parallel_study()
{
    return _parallel_study;
}

std::vector<std::string> input_data::get_paths(bool mc_or_rd)
{
    return mc_or_rd ? _mc_ntuple_paths : _rd_ntuple_paths;
}

void input_data::set_cut_string(std::string cut_string)
{
    _cut_string = cut_string;
}

void input_data::set_path(bool path_or_tree, bool mc_or_rd, std::string_view path)
{
    if (path_or_tree)
    {
        if (mc_or_rd)
        {
            _mc_path = path;
        }
        else
        {
            _rd_path = path;
        }
    }
    else
    {
        _decay_tree = path;
    }
}

void input_data::set_mc_or_rd(bool mc_or_rd)
{
    _mc_or_rd = mc_or_rd;
}

void input_data::set_plot_directory(std::string plot_dir)
{
    _plot_dir = plot_dir;
}

void input_data::set_b0_or_bs(bool b0_or_bs)
{
    _b0_or_bs_signal = b0_or_bs;
}

void input_data::print_data()
{
    std::cout << "\nReal Data NTuple Path: " << _rd_path << '\n';
    std::cout << "MC Data NTuple Path: " << _mc_path << '\n';
    std::cout << "TTree Path: " << _decay_tree << '\n';
    std::cout << "Plot Output Directory: " << _plot_dir << "\n";
    std::cout << "Snapshotted Root File Directory: " << _output_rootfile_dir << "\n";
    std::cout << "MC Background Option: " << _sim_background << "\n";
    std::cout << "Cut String for Distribution Plot: " << _cut_string << "\n";
    std::cout << "Observable Strings: ";
    for (unsigned i{0}; i < _observable_strings.size(); i++)
    {
        std::cout << _observable_strings[i] << ", ";
    }
    std::cout << "\n";

    std::cout << "MC or Real Data Boolean: " << _mc_or_rd << "\n";
    std::cout << "Set B0 or Bs as Signal Boolean: " << _b0_or_bs_signal << "\n";
    std::cout << "Fit D or B Meson Distribution Boolean: " << _fit_d_or_b << "\n";
    std::cout << "Plot both MC and Real Data or Either Boolean: " << _plot_mc_and_data << "\n";
    std::cout << "Print RooFit Output Verbosely: " << _verbose_print << "\n";
    std::cout << "Peak min and max: " << _peak_min << " | " << _peak_max << "\n";

    std::cout << "\nParameter Values: \n";
    for (unsigned i{0}; i < _parameter_values.size(); i++)
    {
        for (unsigned j{0}; j < _parameter_values[i].size(); j++)
        {
            std::cout << _parameter_values[i][j] << ", ";
        }
        std::cout << "\n";
    }
}
