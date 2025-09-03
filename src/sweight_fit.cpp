#include "sweight_fit.h"

#include "BinnedSPlot.h"
#include "fit_results.h"
#include "general_model.h"
#include "meson_models.h"
#include "signal_plot_toolkit.h"
#include "split_by_year_and_polarity.h"
#include "splot.h"
#include "tmva_operations.h"

std::string
generate_pid_cuts(input_data generic_inputs, bool default_or_pid, bool pidgen_or_pidcorr, int track_to_veto = -1)
{
    // Generating PID cuts for either the default branches or the PID
    // corrected branches

    std::string pid_cuts = "";
    std::string pid_suffix = pidgen_or_pidcorr ? generic_inputs._pidgen_suffix : generic_inputs._pidcorr_suffix;
    std::string suffix = default_or_pid ? "_PIDK" : pid_suffix;

    for (unsigned i{0}; i < generic_inputs._pidgen_tracks.size(); i++)
    {
        if ((int) i != track_to_veto)
        {
            pid_cuts += generic_inputs._pidgen_tracks[i] + suffix + generic_inputs._pidgen_track_pidcuts[i]
                        + " && ";
        }
    }
    pid_cuts.erase(pid_cuts.size() - 4, pid_cuts.size() - 1);
    return pid_cuts;
}

std::vector<ROOT::RDF::RNode>
combine_pid_outputs(input_data generic_inputs, tmva_objects tmva_info, int track_to_veto)
{
    std::string output_dir = generic_inputs._output_rootfile_dir + "split_mc_rd_data/";

    std::cout << "Generating combined pidgen dataframes...\n";
    std::vector<std::string> pidgen_mc_files, pidgen_rd_files, pidcorr_mc_files, pidcorr_rd_files;
    std::vector<std::string> mags = {"MagUp", "MagDown"};
    for (std::string year : generic_inputs._pidgen_years)
    {
        for (std::string mag : mags)
        {
            // if (year.compare("2017") == 0) continue;
            pidgen_mc_files.push_back(output_dir + "B2DD_" + mag + "_MC_" + year + "_pidgen2.root");
            pidcorr_mc_files.push_back(output_dir + "B2DD_" + mag + "_MC_" + year + "_pidcorr.root");

            // pidgen_rd_files.push_back(output_dir + "B2DD_" + mag + "_RD_"
            // + year + "_pidgen2.root");
            // pidcorr_rd_files.push_back(output_dir + "B2DD_" + mag + "_RD_"
            // + year + "_pidcorr.root");

            // pidgen_mc_files.push_back(output_dir + "B2DD_" + mag + "_MC_"
            // + year + "_OutputFile.root");
            // pidgen_rd_files.push_back(output_dir + "B2DD_" + mag + "_RD_"
            // + year + "_OutputFile.root");
            // pidcorr_mc_files.push_back(output_dir + "B2DD_" + mag + "_MC_"
            // + year + "_OutputFile.root");
            // pidcorr_rd_files.push_back(output_dir + "B2DD_" + mag + "_RD_"
            // + year + "_OutputFile.root");
            std::cout << "Files added:\n"
                      << pidgen_mc_files.back() << "\n"
                      << "\n"
                      << pidcorr_mc_files.back() << "\n";
            // << pidcorr_rd_files.back() << pidgen_rd_files.back()
            // << "\n";
        }
    }

    std::cout << "Generating datasets...\n";

    std::string tree = generic_inputs._pidgen_tree;
    // std::string tree = "TupleB02DsD_Ds2kkpi_D2kpipi/DecayTree";

    ROOT::RDataFrame* combined_mc_pidgen_dataset = new ROOT::RDataFrame(tree.c_str(), pidgen_mc_files);
    // ROOT::RDataFrame* combined_rd_pidgen_dataset =
    // new ROOT::RDataFrame(tree.c_str(),
    // pidgen_rd_files);

    ROOT::RDataFrame* combined_mc_pidcorr_dataset = new ROOT::RDataFrame(tree.c_str(), pidcorr_mc_files);
    // ROOT::RDataFrame* combined_rd_pidcorr_dataset =
    // new ROOT::RDataFrame(tree.c_str(),
    // pidcorr_rd_files);

    return {combined_mc_pidgen_dataset->Filter("true"), combined_mc_pidcorr_dataset->Filter("true")};
    // combined_rd_pidgen_dataset->Filter("true"),
    // combined_rd_pidcorr_dataset->Filter("true")
    // };
}

fit_objects gen_frames_add_pidcorrected_columns(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::vector<ROOT::RDF::RNode>& data_mc_frames
)
{
    // std::vector<ROOT::RDF::RNode> pid_dfs =
    // combine_pid_outputs(generic_inputs, tmva_info, -1);
    // ROOT::RDF::RNode pidgen_montecarlo_df = pid_dfs[0];
    // ROOT::RDF::RNode pidcorr_montecarlo_df = pid_dfs[1];
    // ROOT::RDF::RNode pidgen_data_df = pid_dfs[1];
    // ROOT::RDF::RNode pidcorr_data_df = pid_dfs[3];

    ROOT::RDataFrame dataframe(generic_inputs.get_path(false, false), generic_inputs._rd_ntuple_paths);

    ROOT::RDataFrame montecarlo(generic_inputs.get_path(false, false), generic_inputs._mc_ntuple_paths);

    ROOT::RDF::RNode datanode = dataframe.Filter("true");
    ROOT::RDF::RNode mcnode = montecarlo.Filter("true");

    ROOT::DisableImplicitMT();

    std::cout << "Dataframes generated\n";
    /*
    for (unsigned i{0}; i < generic_inputs._pidgen_tracks.size(); i++) {
      std::string pidgen_branchname = generic_inputs._pidgen_tracks[i]
      + generic_inputs._pidgen_suffix;
      std::string pidcorr_branchname = generic_inputs._pidgen_tracks[i]
      + generic_inputs._pidcorr_suffix;

      std::cout << "Defining branches " << pidgen_branchname << ", "
      << pidcorr_branchname << "\n";

      // std::vector<double> data_pidgen_values =
      // *(pidgen_data_df.Take<double>(pidgen_branchname.c_str()));

      // auto data_pidgen_functor = [data_pidgen_values](ULong64_t rdfentry) {
      //   return data_pidgen_values.at(rdfentry);
      // };

      // datanode = datanode.Define(pidgen_branchname, data_pidgen_functor,
      // {"rdfentry_"});

      std::vector<double> mc_pidgen_values =
      *(pidgen_montecarlo_df.Take<double>(pidgen_branchname.c_str()));

      // std::cout << "--------- PIDGEN Sizes: " << mc_pidgen_values.size()
      // << ", " << *(mcnode.Count()) << ", "
      // << *(pidgen_montecarlo_df.Count()) << "\n";

      auto mc_pidgen_functor = [mc_pidgen_values] (ULong64_t rdf_entry) {
        return mc_pidgen_values.at(rdf_entry);
      };

      mcnode = mcnode.Define(pidgen_branchname, mc_pidgen_functor,
      {"rdfentry_"});

      // std::vector<double> data_pidcorr_values =
      // *(pidcorr_data_df.Take<double>(pidcorr_branchname.c_str()));

      // auto data_pidcorr_functor = [data_pidcorr_values](ULong64_t rdfentry) {
      //   return data_pidcorr_values.at(rdfentry);
      // };

      // datanode = datanode.Define(pidcorr_branchname, data_pidcorr_functor,
      // {"rdfentry_"});

      std::vector<double> mc_pidcorr_values =
      *(pidcorr_montecarlo_df.Take<double>(pidcorr_branchname.c_str()));

      // std::cout << "--------- PIDCORR Sizes: " << mc_pidcorr_values.size()
      // << ", " << *(mcnode.Count()) << ", "
      // << *(pidcorr_montecarlo_df.Count()) << "\n";

      auto mc_pidcorr_functor = [mc_pidcorr_values] (ULong64_t rdf_entry) {
        return mc_pidcorr_values.at(rdf_entry);
      };

      mcnode = mcnode.Define(pidcorr_branchname, mc_pidcorr_functor, {"rdfentry_"});
    }
    */


    // std::cout << "Filtering data...\n";
    // Need to do PID selections for sweighting and PIDgen comparison later
    // datanode = apply_mva(tmva_info, datanode, tmva_info._mva_name);
    // datanode = datanode.Filter(generate_selection(tmva_info, false));

    // std::cout << "Filtering MC...\n";
    // mcnode = apply_mva(tmva_info, datanode, tmva_info._mva_name);
    // mcnode = mcnode.Filter(generate_selection(tmva_info, true));

    // Generating fit objects
    TH1D* histogram = generate_histogram(datanode, generic_inputs);
    RooRealVar* observable = generate_observable(generic_inputs);
    const char* data_type = generate_data_type(generic_inputs).c_str();
    RooDataHist* roo_data_hist = new RooDataHist(data_type, data_type, RooArgList(*observable), histogram);

    std::cout << "Fit objects generated\n";

    general_model* model = new bmeson_model(generic_inputs, observable, "model_for_sweights");

    RooAbsArg* sig_yield = model->get_signal_yield();
    // comb and hilldini
    RooArgList* backgrounds = model->get_background_yields();

    std::cout << "Model objects generated, fitting model...\n";

    RooFitResult* fit_result = model->fit_to_hist(generic_inputs, roo_data_hist);

    std::cout << "\nFit Results: \n";
    fit_result->printValue(std::cout);
    std::cout << "\n";

    check_fit_convergence(fit_result, generic_inputs);

    RooArgList* observable_and_yields = new RooArgList(*observable, *sig_yield);
    int arg_size{backgrounds->getSize()};

    for (int i{0}; i < arg_size; i++)
    {
        observable_and_yields->add(*(backgrounds->at(i)));
    }

    data_mc_frames = {mcnode, datanode};

    return fit_objects(histogram, observable_and_yields, roo_data_hist, model, fit_result, &datanode);
}

std::vector<ROOT::RDF::RNode*>
apply_sweights(input_data generic_inputs, tmva_objects tmva_info, ROOT::RDF::RNode& dataframe, fit_objects& fitobjs)
{
    std::vector<std::string> observable_strings = generic_inputs.get_observable_strings();
    std::string observable_name = observable_strings[0];

    RooRealVar* observable = dynamic_cast<RooRealVar*>(fitobjs._observable_and_yields->at(0));
    int nbins = std::stoi(observable_strings[4]);
    observable->setBins(nbins);
    double observable_min = std::stod(generic_inputs.get_observable_strings()[5]);
    double observable_max = std::stod(generic_inputs.get_observable_strings()[6]);

    TH1D* histogram = dynamic_cast<TH1D*>(
        dataframe
            .Histo1D(
                {observable_name.c_str(), observable_name.c_str(), nbins, observable_min, observable_max},
                observable_name.c_str()
            )
            ->Clone()
    );

    observable->setBins(nbins);
    RooDataHist* data = new RooDataHist("data", "data", RooArgList(*observable), histogram);

    splot sweights = BinnedSPlot::make_sweights(
        *data,
        fitobjs._model->get_total_model(),
        observable,
        observable_min,
        observable_max
    );

    std::cout << "Number of sweights: " << sweights.results.size() << "\n";

    auto b0_functor = [sweights](const double& mass)
    {
        return sweights(mass, 0);
    };

    auto bs_functor = [sweights](const double& mass)
    {
        return sweights(mass, 1);
    };

    // ROOT::RDF::RNode* b0_sweighted_dataframe =
    // new ROOT::RDF::RNode(dataframe.Define("B0_SWEIGHT", b0_functor,
    // {observable_name.c_str()}));

    // ROOT::RDF::RNode* bs_sweighted_dataframe =
    // new ROOT::RDF::RNode(dataframe.Define("BS_SWEIGHT", bs_functor,
    // {observable_name.c_str()}));

    bool b0_sweights_exist{false};
    bool bs_sweights_exist{false};

    std::vector<std::string> columns = dataframe.GetColumnNames();

    for (std::string column : columns)
    {
        if (column.compare("B0_SWEIGHT") == 0)
        {
            std::cout << "b0_sweights already exist...\n";
            b0_sweights_exist = true;
        }
        if (column.compare("BS_SWEIGHT") == 0)
        {
            std::cout << "bs_sweights already exist...\n";
            bs_sweights_exist = true;
        }
    }

    ROOT::RDF::RNode* b0_sweighted_dataframe;
    ROOT::RDF::RNode* bs_sweighted_dataframe;
    if (!b0_sweights_exist)
    {
        b0_sweighted_dataframe = new ROOT::RDF::RNode(
            dataframe.Define("B0_SWEIGHT", b0_functor, {observable_name.c_str()})
        );
    }
    else
    {
        b0_sweighted_dataframe = new ROOT::RDF::RNode(dataframe.Filter("true"));
    }

    if (!bs_sweights_exist)
    {
        bs_sweighted_dataframe = new ROOT::RDF::RNode(
            dataframe.Define("BS_SWEIGHT", bs_functor, {observable_name.c_str()})
        );
    }
    else
    {
        bs_sweighted_dataframe = new ROOT::RDF::RNode(dataframe.Filter("true"));
    }

    return {b0_sweighted_dataframe, bs_sweighted_dataframe};
}

std::map<std::string, std::tuple<std::string, std::string, std::vector<double>>>
unit_map(input_data generic_inputs)
{
    // Generate map of units, labels, min and max ranges for each variable

    std::map<std::string, std::tuple<std::string, std::string, std::vector<double>>> units;
    units["B0_RHO_BPV"] = std::make_tuple<std::string, std::string, std::vector<double>>(
        "mm",
        "\\rho(B^0)",
        {0, 40.0}
    );

    // For MVA signal background comparison plots
    units["LOG_ONE_MINUS_B0_DIRA_OWNPV"] = std::make_tuple<std::string, std::string, std::vector<double>>(
        "No Units",
        "\\text{log}( 1 - cos(\\theta_{B}))",
        {0.99996, 1.0}
    );
    units["B0_TAU_OVER_TAUERR"] = std::make_tuple<std::string, std::string, std::vector<double>>(
        "No Units",
        "\\tau(B^0) / \\tau_{\\text{err}}(B^0)",
        {0.0, 0.01}
    );

    units["B0_DIRA_OWNPV"] = std::make_tuple<std::string, std::string, std::vector<double>>(
        "No Units",
        "cos(\\theta_{B})",
        {0.99996, 1.0}
    );
    units["B0_ENDVERTEX_CHI2"] = std::make_tuple<std::string, std::string, std::vector<double>>(
        "No Units",
        "\\chi^2_{\\text{endvtx}}(B^0)",
        {0.0, 60.0}
    );
    units["B0_TAU"] = std::make_tuple<std::string, std::string, std::vector<double>>(
        "ns",
        "\\tau(B^0)",
        {0.0, 0.01}
    );
    units["B0_TAUERR"] = std::make_tuple<std::string, std::string, std::vector<double>>(
        "ns",
        "\\tau_{\\text{err}}(B^0)",
        {0.0, 0.005}
    );
    units["B0_P"] = std::make_tuple<std::string, std::string, std::vector<double>>("MeV", "p(B^0)", {0.0, 1e6});
    units["B0_IPCHI2_OWNPV"] = std::make_tuple<std::string, std::string, std::vector<double>>(
        "No Units",
        "\\text{PV }\\chi^2_{\\text{IP}}(B^0)",
        {0.0, 50.0}
    );
    units["B0_VCHI2"] = std::make_tuple<std::string, std::string, std::vector<double>>(
        "No Units",
        "\\chi^2_{\\text{vtx}}(B^0)",
        {0.0, 50.0}
    );

    std::vector<std::string> track_labels = {
        "K^{\\mp}_{1,D_{\\text{s}}^{\\mp}}",
        "K^{\\pm}_{2,D_{\\text{s}}^{\\mp}}",
        "\\pi^{\\mp}_{D_{\\text{s}}^{\\mp}}",
        "K^{\\mp}_{D^{\\pm}}",
        "\\pi^{\\pm}_{1,D^{\\pm}}",
        "\\pi^{\\pm}_{2,D^{\\pm}}"
    };
    for (unsigned i{0}; i < generic_inputs._pidgen_tracks.size(); i++)
    {
        std::string track = generic_inputs._pidgen_tracks[i];
        std::string tr = "(" + track_labels[i] + ")";
        double ptmin{0};
        double pidkmin, pidkmax;
        if (i == 2 || i == 4 || i == 5)
        {
            pidkmin = -200;
            pidkmax = 50;
        }
        else
        {
            pidkmin = -60;
            pidkmax = 150;
        }

        double ptmax = i == 2 ? 1.4e5 : 5e4;


        // Signal background comparison vars
        units["LOG_" + track + "_IPCHI2_OWNPV"] = std::make_tuple<std::string, std::string, std::vector<double>>(
            "No Units",
            ("\\text{log}(\\text{PV }\\chi^2_{\\text{IP}}" + tr + ")"),
            {0, 1e4}
        );

        units[track + "_PT"] = std::make_tuple<std::string, std::string, std::vector<double>>(
            "MeV",
            ("p_{\\text{T}}" + tr),
            {ptmin, ptmax}
        );
        units[track + "_ETA"] = std::make_tuple<std::string, std::string, std::vector<double>>(
            "No Units",
            ("\\eta" + tr),
            {1.5, 5.5}
        );
        units[track + "_P"] = std::make_tuple<std::string, std::string, std::vector<double>>(
            "MeV",
            ("p" + tr),
            {0, 2e5}
        );
        units[track + "_PX"] = std::make_tuple<std::string, std::string, std::vector<double>>(
            "MeV",
            ("p_{\\text{X}}" + tr),
            {-4e4, 4e4}
        );
        units[track + "_PY"] = std::make_tuple<std::string, std::string, std::vector<double>>(
            "MeV",
            ("p_{\\text{Y}}" + tr),
            {-4e4, 4e4}
        );
        units[track + "_PZ"] = std::make_tuple<std::string, std::string, std::vector<double>>(
            "MeV",
            ("p_{\\text{Z}}" + tr),
            {0, 2e5}
        );
        units[track + "_IPCHI2_OWNPV"] = std::make_tuple<std::string, std::string, std::vector<double>>(
            "No Units",
            ("\\text{PV }\\chi^2_{\\text{IP}}" + tr),
            {0, 1e4}
        );
        units[track + "_PIDK"] = std::make_tuple<std::string, std::string, std::vector<double>>(
            "No Units",
            ("DLL_{K}" + tr),
            {pidkmin, pidkmax}
        );
    }

    return units;
}

void plot_pid_corrected_pidk_distributions(
    input_data generic_inputs,
    tmva_objects tmva_info,
    ROOT::RDF::RNode* b0_sweighted_dataframe,
    ROOT::RDF::RNode* montecarlo_df,
    ROOT::RDF::RNode* dataframe,
    std::string pidk_filter,
    std::string pidgen_filter,
    std::string pidcorr_filter,
    int nbins,
    std::string canvas_dir
)
{
    // Plot track PIDK for MC, data and MC with PIDGen and PIDCorr corrections

    double min, max;

    for (unsigned i{0}; i < generic_inputs._pidgen_tracks.size(); i++)
    {
        std::string prefix = generic_inputs._pidgen_tracks[i];
        std::string pid_mva_var = prefix + "_PIDK";
        std::string pidgen_var = prefix + generic_inputs._pidgen_suffix;
        std::cout << "PID original variable: " << pid_mva_var << "\n";
        std::cout << "PIDGen variable: " << pidgen_var << "\n";

        TCanvas* pidgen_canvas = new TCanvas(
            (pid_mva_var + "_pidgen_canvas").c_str(),
            (pid_mva_var + "_pidgen_canvas").c_str(),
            0,
            0,
            600,
            300
        );
        pidgen_canvas->cd();

        // min = *(montecarlo_df.Min(pidgen_var.c_str()));
        // max = *(montecarlo_df.Max(pidgen_var.c_str()));

        if (i == 2 || i == 4 || i == 5)
        {
            min = -200;
            max = 50;
        }
        else
        {
            min = -60;
            max = 150;
        }

        // std::cout << "Generating Sweighted hist...\n";

        TH1D* mva_var_weighted_hist = dynamic_cast<TH1D*>(
            b0_sweighted_dataframe->Filter(pidk_filter)
                .Histo1D(
                    {("sweighted_" + pid_mva_var).c_str(), ("SWeighted " + pid_mva_var).c_str(), nbins, min, max},
                    pid_mva_var.c_str(),
                    "B0_SWEIGHT"
                )
                ->Clone()
        );

        mva_var_weighted_hist->SetLineColor(kRed);
        mva_var_weighted_hist->SetMarkerColor(kBlack);
        mva_var_weighted_hist->Draw("Hist");
        mva_var_weighted_hist->GetXaxis()->SetTitle(pid_mva_var.c_str());
        mva_var_weighted_hist->GetYaxis()->SetTitle("Entries");

        std::cout << "Generating PIDGen hist...\n";
        TH1D* pidgen_var_mc_weighted_hist = dynamic_cast<TH1D*>(
            montecarlo_df->Filter(pidgen_filter)
                .Histo1D(
                    {("pidgen_mc_" + pidgen_var).c_str(),
                     ("MC PIDGen2 Corrected " + pid_mva_var).c_str(),
                     nbins,
                     min,
                     max},
                    pidgen_var.c_str(),
                    "gbr_weight"
                )
                ->Clone()
        );

        pidgen_var_mc_weighted_hist->Scale(
            1.0 * mva_var_weighted_hist->Integral() / pidgen_var_mc_weighted_hist->Integral()
        );

        pidgen_var_mc_weighted_hist->SetLineColor(kGreen);
        pidgen_var_mc_weighted_hist->SetMarkerColor(kBlack);
        pidgen_var_mc_weighted_hist->GetXaxis()->SetTitle(pid_mva_var.c_str());
        pidgen_var_mc_weighted_hist->GetYaxis()->SetTitle("Entries");
        pidgen_var_mc_weighted_hist->Draw("Hist,SAME");


        // TH1D* pidgen_var_rd_weighted_hist =
        // dynamic_cast<TH1D*>(dataframe.Histo1D(
        // {("pidgen_rd_" + pidgen_var).c_str(),
        // ("Data PIDGen2 Corrected " + pid_mva_var).c_str(),
        // nbins, min, max}, pidgen_var.c_str())->Clone());

        // pidgen_var_rd_weighted_hist->Scale(
        // 1.0*mva_var_weighted_hist->Integral()
        // / pidgen_var_rd_weighted_hist->Integral());

        // pidgen_var_rd_weighted_hist->SetLineColor(kOrange);
        // pidgen_var_rd_weighted_hist->SetMarkerColor(kBlack);
        // pidgen_var_rd_weighted_hist->GetXaxis()->SetTitle(
        // pid_mva_var.c_str());
        // pidgen_var_rd_weighted_hist->GetYaxis()->SetTitle("Entries");
        // pidgen_var_rd_weighted_hist->Draw("Hist,SAME");

        // std::cout << "Generating MC hist...\n";
        TH1D* mva_var_mc_hist = dynamic_cast<TH1D*>(
            montecarlo_df->Filter(pidk_filter)
                .Histo1D(
                    {("mc_" + pid_mva_var).c_str(), ("MC " + pid_mva_var).c_str(), nbins, min, max},
                    pid_mva_var.c_str(),
                    "gbr_weight"
                )
                ->Clone()
        );

        mva_var_mc_hist->Scale(1.0 * mva_var_weighted_hist->Integral() / mva_var_mc_hist->Integral());

        mva_var_mc_hist->SetLineColor(kBlue);
        mva_var_mc_hist->SetMarkerColor(kBlack);
        mva_var_mc_hist->GetXaxis()->SetTitle(pid_mva_var.c_str());
        mva_var_mc_hist->GetYaxis()->SetTitle("Entries");
        mva_var_mc_hist->Draw("Hist,SAME");

        pidgen_canvas->SetTitle(("SWeighted Data vs. MC vs. PIDGen2 Corrected"
                                 " MC and Data for "
                                 + pid_mva_var)
                                    .c_str());
        gPad->BuildLegend(0.8, 0.5, 0.97, 0.7, "");

        pidgen_canvas->SaveAs((canvas_dir + pid_mva_var + "_pidgen2_included_comparison.C").c_str());
        pidgen_canvas->SaveAs((canvas_dir + pid_mva_var + "_pidgen2_included_comparison.tex").c_str());
        pidgen_canvas->SaveAs((canvas_dir + pid_mva_var + "_pidgen2_included_comparison.pdf").c_str());
    }

    for (unsigned i{0}; i < generic_inputs._pidgen_tracks.size(); i++)
    {
        std::string prefix = generic_inputs._pidgen_tracks[i];
        std::string pid_mva_var = prefix + "_PIDK";
        std::string pidcorr_var = prefix + generic_inputs._pidcorr_suffix;
        std::cout << "PID original variable: " << pid_mva_var << "\n";
        std::cout << "PIDCorr variable: " << pidcorr_var << "\n";

        TCanvas* pidgen_canvas = new TCanvas(
            (pid_mva_var + "_pidgen_canvas").c_str(),
            (pid_mva_var + "_pidgen_canvas").c_str(),
            0,
            0,
            600,
            300
        );
        pidgen_canvas->cd();

        if (i == 2 || i == 4 || i == 5)
        {
            min = -200;
            max = 50;
        }
        else
        {
            min = -60;
            max = 150;
        }

        // min = *(montecarlo_df.Min(pidcorr_var.c_str()));
        // max = *(montecarlo_df.Max(pidcorr_var.c_str()));

        // std::cout << "Generating Sweighted hist...\n";
        TH1D* mva_var_weighted_hist = dynamic_cast<TH1D*>(
            b0_sweighted_dataframe->Filter(pidk_filter)
                .Histo1D(
                    {("sweighted_" + pid_mva_var).c_str(), ("SWeighted " + pid_mva_var).c_str(), nbins, min, max},
                    pid_mva_var.c_str(),
                    "B0_SWEIGHT"
                )
                ->Clone()
        );

        mva_var_weighted_hist->SetLineColor(kRed);
        mva_var_weighted_hist->SetMarkerColor(kBlack);
        mva_var_weighted_hist->Draw("Hist");
        mva_var_weighted_hist->GetXaxis()->SetTitle(pid_mva_var.c_str());
        mva_var_weighted_hist->GetYaxis()->SetTitle("Entries");

        // std::cout << "Generating PIDCorr hist...\n";
        TH1D* pidcorr_var_mc_weighted_hist = dynamic_cast<TH1D*>(
            montecarlo_df->Filter(pidcorr_filter)
                .Histo1D(
                    {("pidcorr_mc_" + pidcorr_var).c_str(),
                     ("MC PIDCorr Corrected " + pid_mva_var).c_str(),
                     nbins,
                     min,
                     max},
                    pidcorr_var.c_str(),
                    "gbr_weight"
                )
                ->Clone()
        );

        pidcorr_var_mc_weighted_hist->Scale(
            1.0 * mva_var_weighted_hist->Integral() / pidcorr_var_mc_weighted_hist->Integral()
        );

        pidcorr_var_mc_weighted_hist->SetLineColor(kBlack);
        pidcorr_var_mc_weighted_hist->SetMarkerColor(kBlack);
        pidcorr_var_mc_weighted_hist->GetXaxis()->SetTitle(pid_mva_var.c_str());
        pidcorr_var_mc_weighted_hist->GetYaxis()->SetTitle("Entries");
        pidcorr_var_mc_weighted_hist->Draw("Hist,SAME");


        // TH1D* pidcorr_var_rd_weighted_hist =
        // dynamic_cast<TH1D*>(dataframe.Histo1D(
        // {("pidcorr_rd_" + pidcorr_var).c_str(),
        // ("Data PIDCorr Corrected " + pid_mva_var).c_str(),
        // nbins, min, max}, pidcorr_var.c_str())->Clone());

        // pidcorr_var_rd_weighted_hist->Scale(
        // 1.0*mva_var_weighted_hist->Integral()
        // / pidcorr_var_rd_weighted_hist->Integral());

        // pidcorr_var_rd_weighted_hist->SetLineColor(kCyan);
        // pidcorr_var_rd_weighted_hist->SetMarkerColor(kBlack);
        // pidcorr_var_rd_weighted_hist->GetXaxis()->SetTitle(
        // pid_mva_var.c_str());
        // pidcorr_var_rd_weighted_hist->GetYaxis()->SetTitle("Entries");
        // pidcorr_var_rd_weighted_hist->Draw("Hist,SAME");

        // std::cout << "Generating MC hist...\n";
        TH1D* mva_var_mc_hist = dynamic_cast<TH1D*>(
            montecarlo_df->Filter(pidk_filter)
                .Histo1D(
                    {("mc_" + pid_mva_var).c_str(), ("MC " + pid_mva_var).c_str(), nbins, min, max},
                    pid_mva_var.c_str(),
                    "gbr_weight"
                )
                ->Clone()
        );

        mva_var_mc_hist->Scale(1.0 * mva_var_weighted_hist->Integral() / mva_var_mc_hist->Integral());

        mva_var_mc_hist->SetLineColor(kBlue);
        mva_var_mc_hist->SetMarkerColor(kBlack);
        mva_var_mc_hist->GetXaxis()->SetTitle(pid_mva_var.c_str());
        mva_var_mc_hist->GetYaxis()->SetTitle("Entries");
        mva_var_mc_hist->Draw("Hist,SAME");

        pidgen_canvas->SetTitle(("SWeighted Data vs. MC vs. PIDGen2 Corrected"
                                 " MC and Data for "
                                 + pid_mva_var)
                                    .c_str());
        gPad->BuildLegend(0.8, 0.5, 0.97, 0.7, "");

        pidgen_canvas->SaveAs((canvas_dir + pid_mva_var + "_pidcorr_included_comparison.C").c_str());
        pidgen_canvas->SaveAs((canvas_dir + pid_mva_var + "_pidcorr_included_comparison.tex").c_str());
        pidgen_canvas->SaveAs((canvas_dir + pid_mva_var + "_pidcorr_included_comparison.pdf").c_str());
    }
}

void plot_sweighted_data_gbr_weighted_mc_distributions(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::string> mva_variables,
    ROOT::RDF::RNode* b0_sweighted_dataframe,
    ROOT::RDF::RNode* montecarlo_df,
    ROOT::RDF::RNode* dataframe,
    std::string pidk_filter,
    int nbins,
    std::string canvas_dir,
    bool reweighted_mc
)
{
    std::map<std::string, std::tuple<std::string, std::string, std::vector<double>>> units = unit_map(
        generic_inputs
    );

    double min, max;
    double title_size{0.065};
    double label_size{0.06};
    gStyle->SetTitleSize(0.06, "xyz");
    gStyle->SetLabelSize(0.055, "xyz");
    gStyle->SetOptStat(0);
    std::string gbr_unweighted_mc = reweighted_mc ? "GBR MC" : "Unweighted MC";
    for (unsigned i{0}; i < mva_variables.size(); i++)
    {
        TCanvas* mvavar_canvas = new TCanvas(
            (mva_variables[i] + "_canvas").c_str(),
            (mva_variables[i] + "_canvas").c_str(),
            0,
            0,
            600,
            300
        );
        mvavar_canvas->cd();

        // min = *(b0_sweighted_dataframe.Min(mva_variables[i].c_str()));
        // max = *(b0_sweighted_dataframe.Max(mva_variables[i].c_str()));

        std::string unit = std::get<0>(units[mva_variables[i]]);
        std::string label = std::get<1>(units[mva_variables[i]]);
        std::vector<double> minmax = std::get<2>(units[mva_variables[i]]);
        min = minmax[0];
        max = minmax[1];

        double max_height{0};
        TH1D* mva_var_weighted_hist = dynamic_cast<TH1D*>(
            b0_sweighted_dataframe->Filter(pidk_filter)
                .Histo1D(
                    {("sweighted_" + mva_variables[i]).c_str(), "SWeighted Data", nbins, min, max},
                    mva_variables[i].c_str(),
                    "B0_SWEIGHT"
                )
                ->Clone()
        );
        max_height = mva_var_weighted_hist->GetMaximum();

        TH1D* gbr_mva_var_mc_hist = dynamic_cast<TH1D*>(
            montecarlo_df->Filter(pidk_filter)
                .Histo1D(
                    {("mc" + mva_variables[i]).c_str(), "GBR MC", nbins, min, max},
                    mva_variables[i].c_str(),
                    "gbr_weight"
                )
                ->Clone()
        );

        TH1D* uw_mva_var_mc_hist = dynamic_cast<TH1D*>(
            montecarlo_df->Filter(pidk_filter)
                .Histo1D(
                    {("mc" + mva_variables[i]).c_str(), "Unweighted MC", nbins, min, max},
                    mva_variables[i].c_str()
                )
                ->Clone()
        );

        max_height *= 1.1;
        mva_var_weighted_hist->SetMaximum(max_height);
        gbr_mva_var_mc_hist->SetMaximum(max_height);
        uw_mva_var_mc_hist->SetMaximum(max_height);
        mva_var_weighted_hist->SetMinimum(0.0);
        gbr_mva_var_mc_hist->SetMinimum(0.0);
        uw_mva_var_mc_hist->SetMinimum(0.0);

        mva_var_weighted_hist->GetYaxis()->SetTitle("Entries");
        mva_var_weighted_hist->SetMarkerColor(kBlack);
        mva_var_weighted_hist->SetMarkerStyle(21);
        mva_var_weighted_hist->SetMarkerSize(0.3);
        mva_var_weighted_hist->SetLineColor(kBlack);
        mva_var_weighted_hist->SetFillStyle(3359);
        mva_var_weighted_hist->SetFillColor(kBlack);
        mva_var_weighted_hist->GetXaxis()->SetTitle((label + "\\text{ (" + unit + ")}").c_str());
        mva_var_weighted_hist->GetXaxis()->SetTitleSize(title_size);
        mva_var_weighted_hist->GetYaxis()->SetTitleSize(title_size);
        mva_var_weighted_hist->GetXaxis()->SetLabelSize(label_size);
        mva_var_weighted_hist->GetYaxis()->SetLabelSize(label_size);
        mva_var_weighted_hist->GetXaxis()->SetTitleOffset(1.1);
        mva_var_weighted_hist->GetYaxis()->SetTitleOffset(1.1);
        mva_var_weighted_hist->GetXaxis()->SetNdivisions(505);
        mva_var_weighted_hist->GetYaxis()->SetNdivisions(505);

        gPad->Modified();
        gPad->Update();
        gPad->SetLeftMargin(0.15);
        gPad->SetBottomMargin(0.15);

        gbr_mva_var_mc_hist->Scale(1.0 * mva_var_weighted_hist->Integral() / gbr_mva_var_mc_hist->Integral());

        gbr_mva_var_mc_hist->GetYaxis()->SetTitle("Entries");
        gbr_mva_var_mc_hist->SetLineColorAlpha(kBlue, 0.65);
        gbr_mva_var_mc_hist->SetFillColorAlpha(kBlue, 0.65);
        gbr_mva_var_mc_hist->SetFillStyle(3345);
        gbr_mva_var_mc_hist->SetMarkerColorAlpha(kBlue, 0.65);
        gbr_mva_var_mc_hist->SetMarkerStyle(21);
        gbr_mva_var_mc_hist->SetMarkerSize(0.3);
        gbr_mva_var_mc_hist->GetXaxis()->SetTitle((label + "\\text{ (" + unit + ")}").c_str());
        gbr_mva_var_mc_hist->GetXaxis()->SetTitleSize(title_size);
        gbr_mva_var_mc_hist->GetYaxis()->SetTitleSize(title_size);
        gbr_mva_var_mc_hist->GetXaxis()->SetLabelSize(label_size);
        gbr_mva_var_mc_hist->GetYaxis()->SetLabelSize(label_size);
        gbr_mva_var_mc_hist->GetXaxis()->SetTitleOffset(1.1);
        gbr_mva_var_mc_hist->GetYaxis()->SetTitleOffset(1.1);
        gbr_mva_var_mc_hist->GetXaxis()->SetNdivisions(505);
        gbr_mva_var_mc_hist->GetYaxis()->SetNdivisions(505);


        uw_mva_var_mc_hist->Scale(1.0 * mva_var_weighted_hist->Integral() / uw_mva_var_mc_hist->Integral());

        uw_mva_var_mc_hist->GetYaxis()->SetTitle("Entries");
        uw_mva_var_mc_hist->SetMarkerColorAlpha(kRed, 0.35);
        uw_mva_var_mc_hist->SetMarkerStyle(21);
        uw_mva_var_mc_hist->SetMarkerSize(0.3);
        uw_mva_var_mc_hist->SetLineColorAlpha(kRed, 0.35);
        uw_mva_var_mc_hist->SetFillColorAlpha(kRed, 0.35);
        uw_mva_var_mc_hist->SetFillStyle(3354);
        uw_mva_var_mc_hist->GetXaxis()->SetTitle((label + "\\text{ (" + unit + ")}").c_str());
        uw_mva_var_mc_hist->GetXaxis()->SetTitleSize(title_size);
        uw_mva_var_mc_hist->GetYaxis()->SetTitleSize(title_size);
        uw_mva_var_mc_hist->GetXaxis()->SetLabelSize(label_size);
        uw_mva_var_mc_hist->GetYaxis()->SetLabelSize(label_size);
        uw_mva_var_mc_hist->GetXaxis()->SetTitleOffset(1.1);
        uw_mva_var_mc_hist->GetYaxis()->SetTitleOffset(1.1);
        uw_mva_var_mc_hist->GetXaxis()->SetNdivisions(505);
        uw_mva_var_mc_hist->GetYaxis()->SetNdivisions(505);

	double chi2_gbr = mva_var_weighted_hist->Chi2Test(gbr_mva_var_mc_hist, "WW CHI2/NDF");

	// same for unweighted
	double chi2_uw = mva_var_weighted_hist->Chi2Test(uw_mva_var_mc_hist, "WW CHI2/NDF");
        
        std::cout << "=== " << mva_variables[i] << " ===" << std::endl;
        std::cout << "GBR MC vs. Data: Chi2/NDF = " << chi2_gbr << std::endl;
        std::cout << "Unweighted MC vs. Data: Chi2/NDF = " << chi2_uw << std::endl;
	
        mva_var_weighted_hist->Draw("Hist, E1");
        gbr_mva_var_mc_hist->Draw("Hist, E1, SAME");
        uw_mva_var_mc_hist->Draw("Hist, E1, SAME");

        gPad->BuildLegend(0.8, 0.5, 0.97, 0.7, "");

        TLatex* latex = new TLatex();
        latex->SetNDC();
        latex->SetTextFont(42); // standard font
        latex->SetTextAlign(13); // left-top aligned text

	latex->DrawLatex(0.65, 0.88, Form("\\text{GBR } #chi^{2}/\\text{NDF} = %.2f", chi2_gbr));
        latex->DrawLatex(0.65, 0.82, Form("\\text{UW } #chi^{2}/\\text{NDF}  = %.2f", chi2_uw));
        
        mvavar_canvas->SetTitle(("SWeight vs. MC " + mva_variables[i]).c_str());
        mvavar_canvas->SaveAs((canvas_dir + mva_variables[i] + "_comparison_dist.tex").c_str());
        mvavar_canvas->SaveAs((canvas_dir + mva_variables[i] + "_comparison_dist.C").c_str());
        mvavar_canvas->SaveAs((canvas_dir + mva_variables[i] + "_comparison_dist.pdf").c_str());
    }
}

void plot_pt_distributions(
    input_data generic_inputs,
    tmva_objects tmva_info,
    ROOT::RDF::RNode* b0_sweighted_dataframe,
    ROOT::RDF::RNode* montecarlo_df,
    ROOT::RDF::RNode* dataframe,
    std::string pidk_filter,
    int nbins,
    std::string canvas_dir
)
{
    // Showing similarity of sweighted data and
    // reweighted MC cp-symmetric track pt distributions (p1,p2 and p3, z3)

    gStyle->SetTitleSize(0.06, "xyz");
    gStyle->SetLabelSize(0.055, "xyz");
    gStyle->SetOptStat(0);
    std::vector<std::string> first_pt_variables = {"p1_PT", "p3_PT"};
    std::vector<std::string> second_pt_variables = {"p2_PT", "z3_PT"};
    std::vector<std::string> titles = {
        "p_{\\text{T}}(K_{1,D_{\\text{s}}}), p_{\\text{T}}(K_{2,D_{\\text{s}}})",
        {
            "p_{\\text{T}}(\\pi_{D_{\\text{s}}}), p_{\\text{T}}(\\pi_{2,D^{\\pm}})",
        }
    };
    std::vector<std::string> axes = {"p_{\\text{T}}", "p_{\\text{T}}"};
    std::vector<std::vector<std::string>> labels = {
        {"p_{\\text{T}}(K_{1,D_{\\text{s}}})", "p_{\\text{T}}(K_{2,D_{\\text{s}}})"},
        {"p_{\\text{T}}(\\pi_{D_{\\text{s}}})", "p_{\\text{T}}(\\pi_{2,D^{\\pm}})"}
    };


    std::map<std::string, std::tuple<std::string, std::string, std::vector<double>>> units = unit_map(
        generic_inputs
    );

    int ymax{3000};

    // data
    for (unsigned i{0}; i < first_pt_variables.size(); i++)
    {
        std::string both_tracks = first_pt_variables[i] + "_" + second_pt_variables[i];

        TCanvas* canvas = new TCanvas(
            (both_tracks + "_canvas").c_str(),
            (both_tracks + "_canvas").c_str(),
            0,
            0,
            600,
            300
        );
        canvas->cd();

        std::string unit = std::get<0>(units[second_pt_variables[i]]);
        std::vector<double> minmax = std::get<2>(units[second_pt_variables[i]]);
        double min = minmax[0];
        double max = 1.4e4;

        TH1D* first_var_weighted_hist = dynamic_cast<TH1D*>(
            b0_sweighted_dataframe->Filter(pidk_filter)
                .Histo1D({"", (labels[i][0]).c_str(), nbins, min, max}, first_pt_variables[i].c_str(), "B0_SWEIGHT")
                ->Clone()
        );

        first_var_weighted_hist->GetYaxis()->SetTitleOffset(0.7);
        first_var_weighted_hist->GetYaxis()->SetNdivisions(510);
        first_var_weighted_hist->GetXaxis()->SetTitleOffset(0.15);
        first_var_weighted_hist->GetXaxis()->SetNdivisions(510);
        first_var_weighted_hist->GetYaxis()->SetTitle("Candidates (Normalised)");
        first_var_weighted_hist->SetMarkerColor(kBlack);
        first_var_weighted_hist->SetLineColor(kRed);
        first_var_weighted_hist->SetStats(0);
        first_var_weighted_hist->GetXaxis()->SetTitle((axes[i] + "\\text{ (" + unit + ")}").c_str());
        first_var_weighted_hist->SetMaximum(ymax);
        first_var_weighted_hist->Draw("Hist, E1");

        TH1D* second_var_weighted_hist = dynamic_cast<TH1D*>(
            b0_sweighted_dataframe->Filter(pidk_filter)
                .Histo1D({"", (labels[i][1]).c_str(), nbins, min, max}, second_pt_variables[i].c_str(), "B0_SWEIGHT")
                ->Clone()
        );

        second_var_weighted_hist->Scale(
            1.0 * first_var_weighted_hist->Integral() / second_var_weighted_hist->Integral()
        );

        second_var_weighted_hist->GetYaxis()->SetTitleOffset(0.7);
        second_var_weighted_hist->GetYaxis()->SetNdivisions(510);
        second_var_weighted_hist->GetXaxis()->SetTitleOffset(0.15);
        second_var_weighted_hist->GetXaxis()->SetNdivisions(510);
        second_var_weighted_hist->GetYaxis()->SetTitle("Candidates (Normalised)");
        second_var_weighted_hist->SetLineColor(kBlue);
        second_var_weighted_hist->SetMarkerColor(kBlack);
        second_var_weighted_hist->SetStats(0);
        second_var_weighted_hist->GetXaxis()->SetTitle((axes[i] + "\\text{ (" + unit + ")}").c_str());
        second_var_weighted_hist->SetMaximum(ymax);

        second_var_weighted_hist->Draw("Hist, E1, SAME");
        gPad->BuildLegend(0.75, 0.45, 0.97, 0.7, "");

        canvas->SetTitle((titles[i]).c_str());
        canvas->SaveAs((canvas_dir + both_tracks + "_data_comparison_dist.tex").c_str());
        canvas->SaveAs((canvas_dir + both_tracks + "_data_comparison_dist.C").c_str());
        canvas->SaveAs((canvas_dir + both_tracks + "_data_comparison_dist.pdf").c_str());

        TCanvas* mc_canvas = new TCanvas(
            (both_tracks + "_mc_canvas").c_str(),
            (both_tracks + "_mc_canvas").c_str(),
            0,
            0,
            600,
            300
        );
        mc_canvas->cd();

        TH1D* first_var_mc_hist = dynamic_cast<TH1D*>(
            montecarlo_df->Filter(pidk_filter)
                .Histo1D(
                    {"", ("\\text{MC }" + labels[i][0]).c_str(), nbins, min, max},
                    first_pt_variables[i].c_str(),
                    "gbr_weight"
                )
                ->Clone()
        );

        first_var_mc_hist->GetYaxis()->SetTitleOffset(0.7);
        first_var_mc_hist->GetYaxis()->SetNdivisions(510);
        first_var_mc_hist->GetXaxis()->SetTitleOffset(0.15);
        first_var_mc_hist->GetXaxis()->SetNdivisions(510);
        first_var_mc_hist->GetYaxis()->SetTitle("Candidates (Normalised)");
        first_var_mc_hist->SetMarkerColor(kBlack);
        first_var_mc_hist->SetLineColor(kRed);
        first_var_mc_hist->SetStats(0);
        first_var_mc_hist->GetXaxis()->SetTitle((axes[i] + "\\text{ (" + unit + ")}").c_str());
        first_var_mc_hist->SetMaximum(ymax);
        first_var_mc_hist->Draw("Hist, E1");

        TH1D* second_var_mc_hist = dynamic_cast<TH1D*>(
            montecarlo_df->Filter(pidk_filter)
                .Histo1D(
                    {"", ("\\text{MC }" + labels[i][1]).c_str(), nbins, min, max},
                    second_pt_variables[i].c_str(),
                    "gbr_weight"
                )
                ->Clone()
        );

        second_var_mc_hist->Scale(1.0 * first_var_mc_hist->Integral() / second_var_mc_hist->Integral());

        second_var_mc_hist->GetYaxis()->SetTitleOffset(0.7);
        second_var_mc_hist->GetYaxis()->SetNdivisions(510);
        second_var_mc_hist->GetXaxis()->SetTitleOffset(0.15);
        second_var_mc_hist->GetXaxis()->SetNdivisions(510);
        second_var_mc_hist->GetYaxis()->SetTitle("Candidates (Normalised)");
        second_var_mc_hist->SetStats(0);
        second_var_mc_hist->SetLineColor(kBlue);
        second_var_mc_hist->SetMarkerColor(kBlack);
        second_var_mc_hist->GetXaxis()->SetTitle((axes[i] + "\\text{ (" + unit + ")}").c_str());
        second_var_mc_hist->SetMaximum(ymax);

        second_var_mc_hist->Draw("Hist, E1, SAME");
        gPad->BuildLegend(0.75, 0.45, 0.97, 0.7, "");

        mc_canvas->SetTitle((titles[i]).c_str());
        mc_canvas->SaveAs((canvas_dir + both_tracks + "_mc_comparison_dist.tex").c_str());
        mc_canvas->SaveAs((canvas_dir + both_tracks + "_mc_comparison_dist.C").c_str());
        mc_canvas->SaveAs((canvas_dir + both_tracks + "_mc_comparison_dist.pdf").c_str());
    }
}

void plot_sweighted_distributions(input_data generic_inputs, tmva_objects tmva_info)
{
    // Collate split data (no selection applied), sweight and draw
    // training variable and other distributions,
    // compare pt distributions of cp-symmetric tracks.

    std::vector<std::vector<std::string>> data_properties, combined_data_properties, mc_properties,
        combined_mc_properties;
    generic_inputs._data_collection_option = 4;
    collect_split_collated_data(
        generic_inputs,
        tmva_info,
        data_properties,
        combined_data_properties,
        mc_properties,
        combined_mc_properties
    );

    // collect_all_ntuple_paths(generic_inputs, tmva_info);

    std::cout << "\n\nNumber of MC and data files collected: " << generic_inputs._mc_ntuple_paths.size()
              << ", " << generic_inputs._rd_ntuple_paths.size() << "\n";

    std::vector<ROOT::RDF::RNode> data_mc_frames;
    fit_objects fitobjs = gen_frames_add_pidcorrected_columns(generic_inputs, tmva_info, data_mc_frames);

    ROOT::RDF::RNode* montecarlo_df = new ROOT::RDF::RNode(data_mc_frames[0]);
    ROOT::RDF::RNode* dataframe = new ROOT::RDF::RNode(data_mc_frames[1]);

    RooRealVar* observable = dynamic_cast<RooRealVar*>(fitobjs._observable_and_yields->at(0));
    int nbins = std::stoi(generic_inputs.get_observable_strings()[4]);
    observable->setBins(nbins);
    double observable_min = std::stod(generic_inputs.get_observable_strings()[5]);
    double observable_max = std::stod(generic_inputs.get_observable_strings()[6]);
    std::string observable_name = generic_inputs.get_observable_strings()[0];

    std::vector<std::string> categories = {"B0 Cruijff", "Bs Cruijff", "Comb", "B0 Hilldini"};

    std::string canvas_dir = generic_inputs.get_plot_directory() + "sweight_plots/";
    std::filesystem::create_directories(canvas_dir.c_str());

    // for (unsigned i{0}; i < categories.size(); i++) {
    //   TH1D* sweighted_dist =
    //   new TH1D(("sweighted_dist_cat" + std::to_string(i)).c_str(),
    //   ("Sweighted " + categories[i] + " weight distribution").c_str(),
    //   nbins, observable_min, observable_max);
    //   for (unsigned j{0}; j < (unsigned)nbins; j++) {
    //     sweighted_dist->SetBinContent(j, sweights(j, i));
    //   }
    //   TCanvas* sweights_plot =
    //   new TCanvas(("sweights" + std::to_string(i)).c_str(),
    //   "sweights", 0, 0, 600, 400);
    //   sweights_plot->cd();
    //   sweighted_dist->Draw();
    //   sweights_plot->SaveAs((canvas_dir +
    //   "sweights_plot" + std::to_string(i) + ".tex").c_str());
    // }

    std::vector<ROOT::RDF::RNode*>
        sweighted_dataframes = apply_sweights(generic_inputs, tmva_info, *dataframe, fitobjs);

    ROOT::RDF::RNode* b0_sweighted_dataframe = sweighted_dataframes[0];

    ROOT::RDF::RNode* bs_sweighted_dataframe = sweighted_dataframes[1];

    TH1D* b0_weighted_hist = dynamic_cast<TH1D*>(
        b0_sweighted_dataframe
            ->Histo1D(
                {"sweighted_b0_mass", "Sweighted B0 Mass", nbins, observable_min, observable_max},
                observable_name.c_str(),
                "B0_SWEIGHT"
            )
            ->Clone()
    );
    b0_weighted_hist->SetTitle("B0 Sweighted Mass Distribution");

    TH1D* bs_weighted_hist = dynamic_cast<TH1D*>(
        bs_sweighted_dataframe
            ->Histo1D(
                {"sweighted_bs_mass", "Sweighted Bs Mass", nbins, observable_min, observable_max},
                observable_name.c_str(),
                "BS_SWEIGHT"
            )
            ->Clone()
    );
    bs_weighted_hist->SetTitle("BS Sweighted Mass Distribution");

    TCanvas* b0_weighted_canvas = new TCanvas("b0_sweighted_dist", "b0_sweighted_dist", 0, 0, 600, 400);
    b0_weighted_canvas->cd();
    b0_weighted_hist->Draw();
    b0_weighted_canvas->SaveAs((canvas_dir + "b0_sweighted_dist.tex").c_str());

    std::vector<std::string> mva_variables = collect_mva_and_kinematic_variables(generic_inputs);

    for (std::string var : mva_variables)
    {
        tmva_info._columns_for_snapshot.push_back(var);
    }

    std::string pidk_filter = tmva_info._optimal_pidk_req;
    std::string pidgen_filter = pidk_filter;
    std::string pidcorr_filter = pidk_filter;

    boost::replace_all(pidgen_filter, "_PIDK", generic_inputs._pidgen_suffix);
    boost::replace_all(pidcorr_filter, "_PIDK", generic_inputs._pidcorr_suffix);

    // plot_pid_corrected_pidk_distributions(generic_inputs, tmva_info,
    // b0_sweighted_dataframe, montecarlo_df, dataframe,
    // pidk_filter, pidgen_filter, pidcorr_filter, nbins, canvas_dir);

    plot_pt_distributions(
        generic_inputs,
        tmva_info,
        b0_sweighted_dataframe,
        montecarlo_df,
        dataframe,
        pidk_filter,
        nbins,
        canvas_dir
    );

    bool reweighted_mc = generic_inputs._gbr_reweighted;

    plot_sweighted_data_gbr_weighted_mc_distributions(
        generic_inputs,
        tmva_info,
        mva_variables,
        b0_sweighted_dataframe,
        montecarlo_df,
        dataframe,
        pidk_filter,
        nbins,
        canvas_dir,
        reweighted_mc
    );
}
