#include "pull_resultstore.h"

#include "BinnedSPlot.h"
#include "fit_results.h"
#include "meson_models.h"
#include "prs_accessories.h"
#include "PullPlots.h"
#include "ShapeProvider.h"
#include "shared_parameters.h"
#include "signal_plot_toolkit.h"
#include "toy_objects.h"

void pull_resultstore::read_pull_trees(std::string toypull_stats_path)
{
    // Read already written pull results from root file trees

    std::cout << "\nToy pull stats file: " << toypull_stats_path
              << " is already written. Reading from file...\n";
    TFile* toypull_stats_file = TFile::Open(toypull_stats_path.c_str(), "READ");
    TTree* tree = (TTree*) toypull_stats_file->Get("toypull_tree");

    tree->SetBranchAddress("b0acp", &_b0acp);
    tree->SetBranchAddress("bsacp", &_bsacp);
    tree->SetBranchAddress("b0pm", &_b0pm);
    tree->SetBranchAddress("bspm", &_bspm);
    tree->SetBranchAddress("b0pv", &_b0pv);
    tree->SetBranchAddress("bspv", &_bspv);
    tree->SetBranchAddress("b0pw", &_b0pw);
    tree->SetBranchAddress("bspw", &_bspw);

    // Reading from root file TTree
    Long64_t entries = tree->GetEntries();
    std::cout << "Number of tree entries: " << entries << "\n";
    for (int i{0}; i < entries; i++)
    {
        tree->GetEntry(i);

        _b0_acp_values[i] = _b0acp;
        _bs_acp_values[i] = _bsacp;
        _b0_pull_means[i] = _b0pm;
        _bs_pull_means[i] = _bspm;
        _b0_pull_variances[i] = _b0pv;
        _bs_pull_variances[i] = _bspv;
        _b0_pull_widths[i] = _b0pw;
        _bs_pull_widths[i] = _bspw;
    }

    toypull_stats_file->Close();
}

void pull_resultstore::process_sample(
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
)
{
    // Obtain data from nth (iterator) sample of toy study

    // Calc araw value
    RooRealVar* b0acpvar = (RooRealVar*) parameter_data->get(iterator)->find(acp_b0_name.c_str());
    RooRealVar* bsacpvar = (RooRealVar*) parameter_data->get(iterator)->find(acp_bs_name.c_str());
    _b0acpfinal = b0acpvar->getValV();
    _bsacpfinal = bsacpvar->getValV();
    _b0acpfinalerr = b0acpvar->getError();
    _bsacpfinalerr = bsacpvar->getError();
    // Calc pulls
    _b0acppull = ((RooRealVar*) (parameter_data->get(iterator)->find((acp_b0_name + "pull").c_str())))->getValV();
    _bsacppull = ((RooRealVar*) (parameter_data->get(iterator)->find((acp_bs_name + "pull").c_str())))->getValV();
    // Fit values
    _nll = fits_kept[iterator]->minNll();
    std::cout << "nll: " << _nll << "\n";
    _edm = fits_kept[iterator]->edm();
    _fitstatus = fits_kept[iterator]->status();
    std::cout << "fitstatus: " << _fitstatus << "\n";

    // ---- Obtaining dof, chi2, pvalue and sample plots ----
    shared_parameters shared_sample_params(generic_inputs, observable);

    // Creating and filling in pdf from sample fit result:
    // B0 and Bsbar
    bmeson_model positive_p3_sample(generic_inputs, observable, shared_sample_params, "positive");
    // B0bar and Bs
    bmeson_model negative_p3_sample(generic_inputs, observable, shared_sample_params, "negative");

    RooSimultaneous* simultaneous_sample = new RooSimultaneous("sample_pdf", "Sample PDF", *p3_charge);
    simultaneous_sample->addPdf(*positive_p3_sample.get_total_model(), "positive_p3");
    simultaneous_sample->addPdf(*negative_p3_sample.get_total_model(), "negative_p3");

    // Assign fit result to pdf
    assign_sim_pdf_parameters(fits_kept[iterator], simultaneous_sample);

    // Convert dataset kept to TH1 and rebin
    // Two observables in dataset (m, p3_charge)
    std::cout << "Number of entries: " << datasets_kept[iterator]->sumEntries() << "\n";
    RooDataHist* pos_data_hist = new RooDataHist("pos_roodatahist", "Sample RooDataHist", RooArgList(*observable));
    pos_data_hist->add(*datasets_kept[iterator]->reduce("p3_charge==p3_charge::positive_p3"));
    RooDataHist* neg_data_hist = new RooDataHist("neg_roodatahist", "Sample RooDataHist", RooArgList(*observable));
    neg_data_hist->add(*datasets_kept[iterator]->reduce("p3_charge==p3_charge::negative_p3"));

    std::cout << "Sample entries:\n";
    std::cout << "Number of positive entries: " << pos_data_hist->sumEntries() << "\n";
    std::cout << "Number of negative entries: " << neg_data_hist->sumEntries() << "\n";

    // Chi2 calculation
    RooPlot* pos_frame = observable->frame(RooFit::Title("Placeholder frame"), RooFit::Bins(number_of_bins));
    pos_data_hist->plotOn(pos_frame);
    positive_p3_sample.get_total_model()->plotOn(pos_frame);
    // Multiplying by number of bins to get pure chi2
    double chi2pos = pos_frame->chiSquare() * pos_data_hist->numEntries();
    delete pos_frame;
    RooPlot* neg_frame = observable->frame(RooFit::Title("Placeholder frame"), RooFit::Bins(number_of_bins));
    neg_data_hist->plotOn(neg_frame);
    negative_p3_sample.get_total_model()->plotOn(neg_frame);
    double chi2neg = neg_frame->chiSquare() * neg_data_hist->numEntries();
    std::cout << "chi2pos: " << chi2pos << " | chi2neg: " << chi2neg << "\n";
    delete neg_frame;

    // Save plot statistics to tree
    _dof = pos_data_hist->numEntries() + neg_data_hist->numEntries()
           - fits_kept[iterator]->floatParsFinal().getSize();
    _chi2tot = chi2pos + chi2neg;
    _pvalue = TMath::Prob(_chi2tot, _dof);

    // Plot first 5 samples and save to rootfile named after the starting
    // values
    if (iterator <= (num_entries < 5 ? num_entries : 5))
    {
        // Using Tim's BinnedSPlot framework (RooPlot sucks)
        observable->setBins(number_of_bins);
        auto [pos_canvas, pos_hdata, pos_histograms, pos_residual_hist] = BinnedSPlot::make_figure(
            *pos_data_hist,
            positive_p3_sample.get_total_model(),
            observable
        );
        auto [neg_canvas, neg_hdata, neg_histograms, neg_residual_hist] = BinnedSPlot::make_figure(
            *neg_data_hist,
            negative_p3_sample.get_total_model(),
            observable
        );

        int ymax = std::stoi(generic_inputs.get_observable_strings()[7]);

        pos_hdata->GetYaxis()->SetTitleOffset(1.4);
        pos_hdata->SetMinimum(1);
        pos_hdata->SetMaximum(ymax);
        neg_hdata->GetYaxis()->SetTitleOffset(1.4);
        neg_hdata->SetMinimum(1);
        neg_hdata->SetMaximum(ymax);
        // Generate PullPlot object that contains TCanvas,
        // TPads, dimensions e.t.c
        auto pos_pull_plot = PullPlot(
            pos_hdata,
            pos_histograms,
            500,
            400,
            pos_residual_hist,
            ("pos_canvas" + std::to_string(iterator))
        );
        pos_pull_plot.top->SetLogy(true);
        auto neg_pull_plot = PullPlot(
            neg_hdata,
            neg_histograms,
            500,
            400,
            neg_residual_hist,
            ("neg_canvas" + std::to_string(iterator))
        );
        neg_pull_plot.top->SetLogy(true);

        pos_pull_plot.cnv->Write();
        neg_pull_plot.cnv->Write();
    }

    // Cleanup dynamic memory
    delete pos_data_hist;
    delete neg_data_hist;
    delete simultaneous_sample;
}

void pull_resultstore::gen_pull_statistics(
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
)
{
    // Take initial fixed araw values, generate toy study and farm sample
    // statistics to be store in pull_resultstore objects

    // Starting Araw values
    _b0acp = b0acp_fixed;
    _bsacp = bsacp_fixed;
    _b0_acp_values[save_index] = _b0acp;
    _bs_acp_values[save_index] = _bsacp;
    int capacity = pow(acp_count, 2);

    std::cout << "Generating toy study for starting values " << _b0acp << " | " << _bsacp << "...\n";

    std::vector<std::string> observable_strings = generic_inputs.get_observable_strings();
    int number_of_bins = std::stoi(observable_strings[4]);
    observable->setBins(number_of_bins);
    toy_objects toy_objs = sim_objects->generate_acp_toy_study(generic_inputs, samples, _b0acp, _bsacp, true);

    int num_entries = toy_objs._num_convergent_samples;
    RooDataSet* parameter_data = toy_objs._fit_dataset;
    std::vector<RooDataHist*> datasets_kept = toy_objs._sample_datasets;
    std::vector<RooFitResult*> fits_kept = toy_objs._sample_fits;

    if (!(num_entries > 0))
    {
        std::cout << "\nThere were no convergent fits...\n";
        _b0pm = _bspm = _b0pv = _b0pw = _bspv = _bspw = _b0acpfinal = _bsacpfinal = _b0acpfinalerr = _bsacpfinalerr = _nll = _chi2tot = _pvalue = _edm = _fitstatus = _dof = 0;
        result_trees[save_index]->Fill();
        result_trees[capacity]->Fill();
        return;
    }

    std::string acp_b0_name = shared_params->get_acp(true)->GetName();
    std::string acp_bs_name = shared_params->get_acp(false)->GetName();

    // Access araw pulls
    RooRealVar* acp_b0_pull = (RooRealVar*) (parameter_data->get(0)->find((acp_b0_name + "pull").c_str()));
    RooRealVar* acp_bs_pull = (RooRealVar*) (parameter_data->get(0)->find((acp_bs_name + "pull").c_str()));

    // Calculating pull statistics
    _b0pm = parameter_data->mean(*acp_b0_pull);
    std::cout << "b0pm: " << _b0pm << "\n";
    _bspm = parameter_data->mean(*acp_bs_pull);
    std::cout << "bspm: " << _bspm << "\n";
    _b0pv = parameter_data->moment(*acp_b0_pull, 2) / ((double) num_entries - 1);
    _bspv = parameter_data->moment(*acp_bs_pull, 2) / ((double) num_entries - 1);
    _b0pw = parameter_data->sigma(*acp_b0_pull);
    _bspw = parameter_data->sigma(*acp_bs_pull);

    std::cout << "Writing pull stats to tree...\n";
    _b0_pull_means[save_index] = _b0pm;
    _bs_pull_means[save_index] = _bspm;
    _b0_pull_variances[save_index] = _b0pv;
    _b0_pull_widths[save_index] = _b0pw;
    _bs_pull_variances[save_index] = _bspv;
    _bs_pull_widths[save_index] = _bspw;

    result_trees[capacity]->Fill();
    std::string canvas_fullpath = canvas_dir + "/canvas_acpb0sbs" + start_string + ".root";

    TFile* canvas_rootfile = TFile::Open((canvas_fullpath).c_str(), "RECREATE");

    // Obtaining fit parameter data for each convergent sample
    // to store in fit result trees (one entry per j,
    // one tree per i). This loop will not run if there are no
    // entries.
    std::cout << "\nLooping over samples for fit data:\n";
    for (int k{0}; k < num_entries; k++)
    {
        std::cout << "\nProcessing sample: " << k << "...\n";

        this->process_sample(
            k,
            number_of_bins,
            num_entries,
            parameter_data,
            acp_b0_name,
            acp_bs_name,
            fits_kept,
            observable,
            generic_inputs,
            p3_charge,
            datasets_kept
        );

        result_trees[save_index]->Fill();
    }
    canvas_rootfile->Close();
    std::cout << "Samples looped over.\n";
}

void pull_resultstore::write_pull_trees(
    std::string toypull_stats_path,
    input_data generic_inputs,
    int acp_count,
    std::vector<double> acp_values,
    simultaneous_objects* sim_objects,
    int samples,
    shared_parameters* shared_params,
    RooRealVar* observable,
    RooCategory* p3_charge
)
{
    // Generate pull trees and branches for all starting acp value pairs
    // to be serially (not parallel) farmed for pull statistics (and other
    // values). Calling pull statistics generation function to fill these
    // trees and them write sthem to toypull_stats_path

    std::cout << "\nToy pull stats file: " << toypull_stats_path
              << " cannot be found. Creating new "
                 "file, canvas directory and writing pull statistics from acp_values...\n";

    std::string canvas_dir = generic_inputs.get_output_rootfile_directory() + "toy_canvases";
    std::filesystem::create_directories(canvas_dir.c_str());

    int capacity = pow(acp_count, 2);
    // Writing TTrees to root file (filling takes place within for loop)
    std::vector<TTree*> result_trees(capacity + 1);
    std::vector<std::string> starting_values;

    // Canvas filename and toypull stats treename unique tag
    // generation (identified by starting acp values)
    for (int i{0}; i < acp_count; i++)
    {
        for (int j{0}; j < acp_count; j++)
        {
            std::stringstream ss, ss2;
            ss << std::fixed << std::setprecision(3) << acp_values[i];
            ss2 << std::fixed << std::setprecision(3) << acp_values[j];
            std::string acp1 = ss.str();
            std::string acp2 = ss2.str();
            boost::replace_all(acp1, "-", "minus_");
            boost::replace_all(acp2, "-", "minus_");
            boost::replace_all(acp1, ".", "_point_");
            boost::replace_all(acp2, ".", "_point_");

            starting_values.push_back(acp1 + "_" + acp2);
        }
    }

    std::cout << "Generating result tree for each starting value"
                 " pair...\n";
    // i < capacity trees are used to store sample statistics
    // (not pull mean, width and variance)
    for (int i{0}; i < capacity; i++)
    {
        result_trees[i] = new TTree(("fitres_tree_acpb0bs_" + starting_values[i]).c_str(), "toyfitresult_tree");

        result_trees[i]->Branch("b0acpfinal", &_b0acpfinal, "b0acpfinal/D");
        result_trees[i]->Branch("bsacpfinal", &_bsacpfinal, "bsacpfinal/D");
        result_trees[i]->Branch("b0acpfinalerr", &_b0acpfinalerr, "b0acpfinalerr/D");
        result_trees[i]->Branch("bsacpfinalerr", &_bsacpfinalerr, "bsacpfinalerr/D");
        result_trees[i]->Branch("nll", &_nll, "nll/D");
        result_trees[i]->Branch("chi2tot", &_chi2tot, "chi2tot/D");
        result_trees[i]->Branch("dof", &_dof, "dof/I");
        result_trees[i]->Branch("pvalue", &_pvalue, "pvalue/D");
        result_trees[i]->Branch("edm", &_edm, "edm/D");
        result_trees[i]->Branch("fitstatus", &_fitstatus, "fitstatus/I");
        result_trees[i]->Branch("b0acppull", &_b0acppull, "b0acppull/D");
        result_trees[i]->Branch("bsacppull", &_bsacppull, "bsacppull/D");
    }

    // Final tree is for pull data
    result_trees[capacity] = new TTree("toypull_tree", "toypull_tree");
    TTree* tree = result_trees[capacity];

    tree->Branch("b0acp", &_b0acp, "b0acp/D");
    tree->Branch("bsacp", &_bsacp, "bsacp/D");
    tree->Branch("b0pm", &_b0pm, "b0pm/D");
    tree->Branch("bspm", &_bspm, "bspm/D");
    tree->Branch("b0pv", &_b0pv, "b0pv/D");
    tree->Branch("bspv", &_bspv, "bspv/D");
    tree->Branch("b0pw", &_b0pw, "b0pw/D");
    tree->Branch("bspw", &_bspw, "bspw/D");

    std::cout << "Fitting to real data first...\n";
    sim_objects->fit_pdfs(generic_inputs);
    std::cout << "\nFilling result trees:\n";
    for (int i{0}; i < acp_count; i++)
    {
        for (int j{0}; j < acp_count; j++)
        {
            int save_index = i * acp_count + j;

            this->gen_pull_statistics(
                acp_values[i],
                acp_values[j],
                save_index,
                samples,
                canvas_dir,
                generic_inputs,
                observable,
                sim_objects,
                shared_params,
                result_trees,
                acp_count,
                starting_values[save_index],
                p3_charge
            );
        }
    }

    TFile* toypull_stats_file = TFile::Open((toypull_stats_path).c_str(), "RECREATE");
    for (unsigned i{0}; i < result_trees.size(); i++)
    {
        result_trees[i]->Write();
    }
    toypull_stats_file->Close();

    std::cout << "Printing pull tree:\n";
    tree->Print();
    std::cout << "Printing first fit result tree:\n";
    result_trees[0]->Print();

    std::cout << "\nWriting pull statistics to text file for readability"
                 ". File located in plot_dir folder...\n";
    std::ofstream pull_output;
    std::string plot_dir = generic_inputs.get_plot_directory();
    pull_output.open(plot_dir + "pull_data_output.txt");
    int setwidth{12};
    if (pull_output.is_open())
    {
        std::cout << "Pull data output sent to " << plot_dir << "pull_data_output.txt\n";

        pull_output << "A_RAW_B0       A_RAW_BS       B0_PM"
                       "        B0_PV        B0_PW        BS_PM"
                       "        BS_PV        BS_PW\n";
        pull_output << std::setprecision(7) << std::fixed;
    }
    else
    {
        std::cout << "\nPull data file did not open\n";
    }

    std::cout << "\n";
    for (int i{0}; i < capacity; i++)
    {
        pull_output << _b0_acp_values[i] << " ";
        pull_output << std::setw(setwidth) << _bs_acp_values[i] << ",";
        pull_output << std::setw(setwidth) << _b0_pull_means[i] << ",";
        pull_output << std::setw(setwidth) << _b0_pull_variances[i] << ",";
        pull_output << std::setw(setwidth) << _b0_pull_widths[i] << ",";
        pull_output << std::setw(setwidth) << _bs_pull_means[i] << ",";
        pull_output << std::setw(setwidth) << _bs_pull_variances[i] << ",";
        pull_output << std::setw(setwidth) << _bs_pull_widths[i] << "\n";
    }

    pull_output.close();
}

void pull_resultstore::write_single_study(
    std::string toypull_stats_path,
    input_data generic_inputs,
    double b0acp_fixed,
    double bsacp_fixed,
    simultaneous_objects* sim_objects,
    int samples,
    shared_parameters* shared_params,
    RooRealVar* observable,
    RooCategory* p3_charge
)
{
    // Pull result generation for singular toy study (can be used in parallel
    // via htcondor)

    std::cout << "Calculating study for single point (probably in parallel)"
                 " acp(b0,bs) = ("
              << b0acp_fixed << ", " << bsacp_fixed << ")\n";

    std::string canvas_dir = generic_inputs.get_output_rootfile_directory() + "toy_canvases";
    std::filesystem::create_directories(canvas_dir.c_str());

    // One sample stats tree and one pull stats tree
    std::vector<TTree*> result_trees(2);
    std::stringstream ss, ss2;
    ss << std::fixed << std::setprecision(3) << b0acp_fixed;
    ss2 << std::fixed << std::setprecision(3) << bsacp_fixed;
    std::string acp1 = ss.str();
    std::string acp2 = ss2.str();
    boost::replace_all(acp1, "-", "minus_");
    boost::replace_all(acp2, "-", "minus_");
    boost::replace_all(acp1, ".", "_point_");
    boost::replace_all(acp2, ".", "_point_");
    std::string start_string = acp1 + "_" + acp2;

    result_trees[0] = new TTree(("fitres_tree_acpb0bs_" + start_string).c_str(), "toyfitresult_tree");

    result_trees[0]->Branch("b0acpfinal", &_b0acpfinal, "b0acpfinal/D");
    result_trees[0]->Branch("bsacpfinal", &_bsacpfinal, "bsacpfinal/D");
    result_trees[0]->Branch("b0acpfinalerr", &_b0acpfinalerr, "b0acpfinalerr/D");
    result_trees[0]->Branch("bsacpfinalerr", &_bsacpfinalerr, "bsacpfinalerr/D");
    result_trees[0]->Branch("nll", &_nll, "nll/D");
    result_trees[0]->Branch("chi2tot", &_chi2tot, "chi2tot/D");
    result_trees[0]->Branch("dof", &_dof, "dof/I");
    result_trees[0]->Branch("pvalue", &_pvalue, "pvalue/D");
    result_trees[0]->Branch("edm", &_edm, "edm/D");
    result_trees[0]->Branch("fitstatus", &_fitstatus, "fitstatus/I");
    result_trees[0]->Branch("b0acppull", &_b0acppull, "b0acppull/D");
    result_trees[0]->Branch("bsacppull", &_bsacppull, "bsacppull/D");

    // Final tree is for pull data
    result_trees[1] = new TTree("toypull_tree", "toypull_tree");
    TTree* tree = result_trees[1];

    tree->Branch("b0acp", &_b0acp, "b0acp/D");
    tree->Branch("bsacp", &_bsacp, "bsacp/D");
    tree->Branch("b0pm", &_b0pm, "b0pm/D");
    tree->Branch("bspm", &_bspm, "bspm/D");
    tree->Branch("b0pv", &_b0pv, "b0pv/D");
    tree->Branch("bspv", &_bspv, "bspv/D");
    tree->Branch("b0pw", &_b0pw, "b0pw/D");
    tree->Branch("bspw", &_bspw, "bspw/D");

    std::cout << "Fitting to real data first...\n";
    sim_objects->fit_pdfs(generic_inputs);
    std::cout << "\nFilling result trees:\n";

    // Gen only once
    this->gen_pull_statistics(
        b0acp_fixed,
        bsacp_fixed,
        0,
        samples,
        canvas_dir,
        generic_inputs,
        observable,
        sim_objects,
        shared_params,
        result_trees,
        1,
        start_string,
        p3_charge
    );

    // Write results to specific folder for single araw pair calculation
    std::cout << "Saving trees to root file...\n";
    // Add the pull distributions to the trees
    // Removing .root from end, adding araw vals, adding .root at the end
    std::string parallel_dir = generic_inputs.get_output_rootfile_directory() + "parallel_toy_outputs";
    std::filesystem::create_directories(parallel_dir.c_str());
    std::string toypull_singlestudy_path = parallel_dir + "/" + std::to_string(samples) + "sample_toystudy_"
                                           + start_string + ".root";
    TFile* toypull_single_file = TFile::Open((toypull_singlestudy_path).c_str(), "RECREATE");
    for (unsigned i{0}; i < 2; i++)
    {
        result_trees[i]->Write();
    }
    toypull_single_file->Close();
}

pull_resultstore::pull_resultstore()
{
    // Default constructor for pull_resultstore (used in
    // collate_parallel_results)

    _b0_acp_values = {};
    _bs_acp_values = {};
    _b0_pull_means = {};
    _b0_pull_variances = {};
    _b0_pull_widths = {};
    _bs_pull_means = {};
    _bs_pull_variances = {};
    _bs_pull_widths = {};

    _b0acp = 0;
    _bsacp = 0;
    _b0pm = 0;
    _bspm = 0;
    _b0pv = 0;
    _bspv = 0;
    _b0pw = 0;
    _bspw = 0;
    _b0acpfinal = 0;
    _bsacpfinal = 0;
    _b0acpfinalerr = 0;
    _bsacpfinalerr = 0;
    _nll = 0;
    _chi2tot = 0;
    _pvalue = 0;
    _edm = 0;
    _b0acppull = 0;
    _bsacppull = 0;
    _fitstatus = 0;
    _dof = 0;
}

pull_resultstore::pull_resultstore(
    std::string toypull_stats_path,
    input_data generic_inputs,
    int acp_count,
    std::vector<double> acp_values,
    simultaneous_objects* sim_objects,
    int samples,
    shared_parameters* shared_params,
    RooRealVar* observable,
    RooCategory* p3_charge,
    double b0acp_fixed,
    double bsacp_fixed
)
{
    // pull_resultstore parameterized constructor, choosing between result
    // read, single (possibly parallel if you specify) study calculation write
    // or multiple (serial) study calculation write
    int capacity = pow(acp_count, 2);

    _b0_acp_values.reserve(capacity);
    _bs_acp_values.reserve(capacity);
    _b0_pull_means.reserve(capacity);
    _bs_pull_means.reserve(capacity);
    _b0_pull_variances.reserve(capacity);
    _bs_pull_variances.reserve(capacity);
    _b0_pull_widths.reserve(capacity);
    _bs_pull_widths.reserve(capacity);

    if (generic_inputs.get_parallel_study())
    {
        write_single_study(
            toypull_stats_path,
            generic_inputs,
            b0acp_fixed,
            bsacp_fixed,
            sim_objects,
            samples,
            shared_params,
            observable,
            p3_charge
        );
    }
    else if (!(gSystem->AccessPathName(toypull_stats_path.c_str())))
    {
        read_pull_trees(toypull_stats_path);
    }
    else
    {
        write_pull_trees(
            toypull_stats_path,
            generic_inputs,
            acp_count,
            acp_values,
            sim_objects,
            samples,
            shared_params,
            observable,
            p3_charge
        );
    }
}

double_vectors pull_resultstore::pullvec_output()
{
    // Return pull vectors

    return {
        _b0_acp_values,
        _bs_acp_values,
        _b0_pull_means,
        _b0_pull_variances,
        _b0_pull_widths,
        _bs_pull_means,
        _bs_pull_variances,
        _bs_pull_widths
    };
}