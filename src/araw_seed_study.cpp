#include "araw_seed_study.h"
// #include "meson_models.h"
#include "fit_results.h"
#include "ShapeProvider.h"
#include "signal_plot_toolkit.h"
#include "simultaneous_objects.h"
#include "tmva_operations.h"

std::tuple<double, double, double> mean_stddev_rms_calc(std::vector<double> acp_distribution)
{
    // Calc statistics of Araw distributions

    double sum = std::accumulate(acp_distribution.begin(), acp_distribution.end(), 0.0);
    double mean = sum / acp_distribution.size();
    double rms{0};
    for (double val : acp_distribution)
    {
        rms += std::pow(val, 2);
    }
    rms = std::sqrt(rms / (1.0 * acp_distribution.size()));
    std::vector<double> diff(acp_distribution.size());
    std::transform(
        acp_distribution.begin(),
        acp_distribution.end(),
        diff.begin(),
        [mean](double x)
        {
            return x - mean;
        }
    );

    double sq_sum = std::inner_product(diff.begin(), diff.end(), diff.begin(), 0.0);
    double stdev = std::sqrt(sq_sum / acp_distribution.size());

    return std::make_tuple(mean, stdev, rms);
}

void plot_acp_seed_dist(input_data generic_inputs, std::vector<double> acp_distribution, std::string varname)
{
    // Plotting A_raw distribution from multiple random seed CB ID branches
    std::string varname_copy = varname;
    varname_copy.erase(std::remove(varname_copy.begin(), varname_copy.end(), ' '), varname_copy.end());

    double min = *std::min_element(acp_distribution.begin(), acp_distribution.end());
    double max = *std::max_element(acp_distribution.begin(), acp_distribution.end());

    int nbins = generic_inputs.get_nbins_seeded();
    TH1* histogram = new TH1D(
        (varname_copy).c_str(),
        (varname + " Distribution;" + varname + ";Entries").c_str(),
        nbins,
        min,
        max
    );
    for (unsigned i{0}; i < acp_distribution.size(); i++)
    {
        histogram->Fill(acp_distribution[i]);
    }
    // histogram->Draw()
    histogram->Fit("gaus", "LSE");
    gStyle->SetOptFit(1);
    gPad->Draw();
    TCanvas* canvas = new TCanvas((varname_copy + "_canvas").c_str(), (varname + " Canvas").c_str(), 1000, 1000);
    canvas->cd();
    histogram->Draw();
    std::string plot_dir = generic_inputs.get_plot_directory();
    canvas->SaveAs((plot_dir + varname_copy + "_distribution.tex").c_str());
}

void plot_acperror_scatter(input_data generic_inputs, double_vectors acp_distributions)
{
    // Plots a scatter graph that compares the A_raw errors for B0 and Bs

    double b0error_acpmin = *std::min_element(acp_distributions[1].begin(), acp_distributions[1].end());
    double b0error_acpmax = *std::max_element(acp_distributions[1].begin(), acp_distributions[1].end());
    double bserror_acpmin = *std::min_element(acp_distributions[3].begin(), acp_distributions[3].end());
    double bserror_acpmax = *std::max_element(acp_distributions[3].begin(), acp_distributions[3].end());

    int nbins = generic_inputs.get_nbins_seeded();

    TH2D* acp_scatter_hist = new TH2D(
        "b0_bs_error_hist",
        "B0 A_raw Error vs. Bs A_raw error; B0 A_raw Error; Bs A_raw Error",
        nbins,
        b0error_acpmin,
        b0error_acpmax,
        nbins,
        bserror_acpmin,
        bserror_acpmax
    );

    for (unsigned i{0}; i < acp_distributions[1].size(); i++)
    {
        acp_scatter_hist->Fill(acp_distributions[1][i], acp_distributions[3][i]);
    }

    TCanvas* canvas = new TCanvas("scatter_canvas", "scatter_canvas", 1000, 1000);
    canvas->Divide(1, 2);

    canvas->cd(1);
    acp_scatter_hist->Draw("SCAT");
    canvas->cd(2);
    acp_scatter_hist->Draw("COLZ");
    canvas->SaveAs((generic_inputs.get_plot_directory() + "b0bs_error_scatter.tex").c_str());
}

void multiple_seed_acp_dist(input_data generic_inputs, tmva_objects tmva_info)
{
    // Fits A_raw to an ntuple containing multiple charged-blinded p3_ID
    // distributions (generated from one_or_multiple_branches in
    // tmva_application) and averages the result (checking for bias).
    // Also plots the distributions of the A_raw statistics.

    TFile* acp_distfile;
    int number_of_branches = tmva_info._new_cb_branches;
    std::string acpdist_path = generic_inputs.get_output_rootfile_directory() + "seed1000_acp_dists.root";
    std::cout << "Full Araw dist file path: " << acpdist_path << "\n";

    std::vector<double> b0_acp_values, b0_acp_errors, bs_acp_values, bs_acp_errors;
    double b0acp, b0acperr, bsacp, bsacperr;

    // If you can access the distribution file, open it to read out the
    // distribution vectors
    if (!(gSystem->AccessPathName(acpdist_path.c_str())))
    {
        std::cout << "\nAraw distributions file is already written. "
                     "Reading from file...\n";
        acp_distfile = TFile::Open(acpdist_path.c_str(), "READ");
        TTree* tree = (TTree*) acp_distfile->Get("acpdists_tree");

        tree->SetBranchAddress("b0acp", &b0acp);
        tree->SetBranchAddress("b0acperr", &b0acperr);
        tree->SetBranchAddress("bsacp", &bsacp);
        tree->SetBranchAddress("bsacperr", &bsacperr);

        // Reading from root file TTree
        Long64_t entries = tree->GetEntries();
        std::cout << "Number of tree entries: " << entries << "\n";
        for (int i{0}; i < entries; i++)
        {
            tree->GetEntry(i);

            b0_acp_values.push_back(b0acp);
            b0_acp_errors.push_back(b0acperr);
            bs_acp_values.push_back(bsacp);
            bs_acp_errors.push_back(bsacperr);
        }

        acp_distfile->Close();

        // Else generate the vectors and write them to the file
    }
    else
    {
        std::cout << "\nAraw distribution file cannot be found. Creating new "
                     "file and writing Araw values + errors...\n";
        acp_distfile = TFile::Open(acpdist_path.c_str(), "CREATE");
        if (acp_distfile->IsZombie())
        {
            std::cout << "Error opening file.\n";
            exit(-1);
        }

        // Writing TTree to root file (filling takes place within for loop)
        TTree* tree = new TTree("acpdists_tree", "acpdists_tree");
        tree->Branch("b0acp", &b0acp, "b0acp/D");
        tree->Branch("b0acperr", &b0acperr, "b0acperr/D");
        tree->Branch("bsacp", &bsacp, "bsacp/D");
        tree->Branch("bsacperr", &bsacperr, "bsacperr/D");

        if (number_of_branches > 1)
        {
            std::vector<int> unique_seeds(number_of_branches);
            std::iota(std::begin(unique_seeds), std::end(unique_seeds), 1);

            std::cout << "\nGenerating and fitting simultaneous fits to " << number_of_branches
                      << " CB ID branches...\n";
            for (unsigned i{0}; i < unique_seeds.size(); i++)
            {
                simultaneous_objects sim_objects(generic_inputs, tmva_info, unique_seeds[i]);
                sim_objects.fit_pdfs(generic_inputs);
                b0acp = sim_objects.get_shared_params()->get_acp(true)->getValV();
                b0_acp_values.push_back(b0acp);
                b0acperr = sim_objects.get_shared_params()->get_acp(true)->getError();
                b0_acp_errors.push_back(b0acperr);
                bsacp = sim_objects.get_shared_params()->get_acp(false)->getValV();
                bs_acp_values.push_back(bsacp);
                bsacperr = sim_objects.get_shared_params()->get_acp(false)->getError();
                bs_acp_errors.push_back(bsacperr);
                tree->Fill();
            }

            std::cout << "Printing tree:\n";
            tree->Print();
            tree->Write();

            acp_distfile->Close();
        }
        else
        {
            std::cout << "There is < two charge ID branches in the config file. "
                         "Multiple seed Araw distributions are not possible.\n";
        }
    }

    double_vectors acp_distributions = {b0_acp_values, b0_acp_errors, bs_acp_values, bs_acp_errors};

    std::vector<std::string> varnames = {"B0 A_raw", "B0 A_raw error", "Bs A_raw", "Bs A_raw error"};

    std::cout << "\n";
    for (unsigned i{0}; i < acp_distributions.size(); i++)
    {
        std::tuple<double, double, double> mean_stddev_rms = mean_stddev_rms_calc(acp_distributions[i]);

        std::cout << varnames[i] << " mean: " << std::get<0>(mean_stddev_rms) << "\n";
        std::cout << varnames[i] << " standard deviation: " << std::get<1>(mean_stddev_rms) << "\n";

        plot_acp_seed_dist(generic_inputs, acp_distributions[i], varnames[i]);
    }

    plot_acperror_scatter(generic_inputs, acp_distributions);
}
