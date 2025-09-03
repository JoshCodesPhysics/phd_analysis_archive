#include "tmva_training_plots.h"

#include "BinnedSPlot.h"
#include "fit_results.h"
#include "general_model.h"
#include "meson_models.h"
#include "signal_plot_toolkit.h"
#include "split_by_year_and_polarity.h"
#include "splot.h"
#include "sweight_fit.h"
#include "tmva_operations.h"

void mva_variable_transform(
    std::vector<std::string>& mva_variables,
    ROOT::RDF::RNode& signal,
    ROOT::RDF::RNode& background
)
{
    // Add logs and fractions and all that to the variables, as they were
    // in MVA training

    std::vector<std::string> transformed_variables(mva_variables.size(), "");

    auto log_dira_functor = [](double b0_dira_ownpv)
    {
        return log(1.0 - b0_dira_ownpv);
    };
    auto lifetime_functor = [](double b0_lifetime, double b0_lifetime_err)
    {
        return b0_lifetime / b0_lifetime_err;
    };
    auto log_ipchi2_ownpv_functor = [](double ipchi2_ownpv)
    {
        return log(ipchi2_ownpv);
    };

    for (unsigned i{0}; i < mva_variables.size(); i++)
    {
        std::string var = mva_variables[i];
        std::cout << "Variable being transformed: " << var << "\n";
        if (var.compare("B0_DIRA_OWNPV") == 0)
        {
            mva_variables[i] = "LOG_ONE_MINUS_B0_DIRA_OWNPV";
            signal = signal.Define(mva_variables[i], log_dira_functor, {var});
            background = background.Define(mva_variables[i], log_dira_functor, {var});
        }
        else if (var.compare("B0_TAU") == 0 || var.compare("B0_TAUERR") == 0)
        {
            mva_variables[i] = "B0_TAU_OVER_TAUERR";

            if (var.compare("B0_TAU") == 0)
            {
                signal = signal.Define(mva_variables[i], lifetime_functor, {"B0_TAU", "B0_TAUERR"});
                background = background.Define(mva_variables[i], lifetime_functor, {"B0_TAU", "B0_TAUERR"});
            }
        }
        else if (var.find("IPCHI2") != std::string::npos)
        {
            mva_variables[i] = "LOG_" + var;

            signal = signal.Define(mva_variables[i], log_ipchi2_ownpv_functor, {var});
            background = background.Define(mva_variables[i], log_ipchi2_ownpv_functor, {var});
        }
        else
        {
        }
        std::cout << "New label: " << mva_variables[i] << "\n";
    }
}

void mc_vs_background_training_variables(
    input_data generic_inputs,
    tmva_objects tmva_info,
    TCut signal_cut,
    TCut background_cut
)
{
    collect_all_ntuple_paths(generic_inputs, tmva_info);

    std::cout << "\n\nNumber of MC and data files collected: " << generic_inputs._mc_ntuple_paths.size()
              << ", " << generic_inputs._rd_ntuple_paths.size() << "\n";

    ROOT::RDataFrame dataframe(generic_inputs.get_path(false, false), generic_inputs._rd_ntuple_paths);

    ROOT::RDataFrame montecarlo_df(generic_inputs.get_path(false, false), generic_inputs._mc_ntuple_paths);

    std::cout << "Mass Cuts: " << std::string(signal_cut) << ", " << std::string(background_cut) << "\n";


    ROOT::RDF::RNode signal = dataframe.Filter(std::string(signal_cut));
    ROOT::RDF::RNode background = montecarlo_df.Filter(std::string(background_cut));

    std::string canvas_dir = generic_inputs.get_plot_directory() + "signal_background_plots/";
    std::filesystem::create_directories(canvas_dir.c_str());

    std::vector<std::string> mva_variables = collect_mva_variables(generic_inputs);
    std::vector<std::string> original_mva_variables = mva_variables;
    // Transforms variables to mva training versions
    mva_variable_transform(mva_variables, signal, background);

    // signal.Display(mva_variables)->Print();
    // background.Display(mva_variables)->Print();

    std::map<std::string, std::tuple<std::string, std::string, std::vector<double>>> units = unit_map(
        generic_inputs
    );

    std::string pidk_filter = tmva_info._optimal_pidk_req;
    int nbins{150};
    double title_size{0.065};
    double label_size{0.06};
    gStyle->SetTitleSize(0.06, "xyz");
    gStyle->SetLabelSize(0.055, "xyz");
    gStyle->SetOptStat(0);

    std::cout << "Plotting variables...\n";

    // Replace hist var with transformed variables, and keep labels
    // mva_variables
    for (unsigned i{0}; i < mva_variables.size(); i++)
    {
        std::cout << "\n---- " << mva_variables[i] << " ---- \n";
        TCanvas* mvavar_canvas = new TCanvas(
            (mva_variables[i] + "_canvas").c_str(),
            (mva_variables[i] + "_canvas").c_str(),
            0,
            0,
            600,
            300
        );
        mvavar_canvas->cd();

        double min = *(signal.Min(mva_variables[i].c_str()));
        double max = *(signal.Max(mva_variables[i].c_str()));

        std::string unit = std::get<0>(units[mva_variables[i]]);
        std::string label = std::get<1>(units[mva_variables[i]]);
        // std::vector<double> minmax =
        // std::get<2>(units[original_mva_variables[i]]);
        // double min = minmax[0];
        // double max = minmax[1];

        // THStack hstack("", (mva_variables[i]).c_str(), nbins, min, max);

        TH1D* mva_var_background_hist = dynamic_cast<TH1D*>(
            background.Filter(pidk_filter)
                .Histo1D({"", "Background", nbins, min, max}, mva_variables[i].c_str())
                ->Clone()
        );

        mva_var_background_hist->GetYaxis()->SetTitle("1 / N");
        mva_var_background_hist->SetMarkerColor(kBlack);
        mva_var_background_hist->SetMarkerStyle(21);
        mva_var_background_hist->SetMarkerSize(0.7);
        mva_var_background_hist->SetFillStyle(3001);
        mva_var_background_hist->SetLineColor(kRed);
        mva_var_background_hist->SetFillColor(kRed);
        mva_var_background_hist->GetXaxis()->SetTitle((label + "\\text{ (" + unit + ")}").c_str());
        mva_var_background_hist->GetXaxis()->SetTitleSize(title_size);
        mva_var_background_hist->GetYaxis()->SetTitleSize(title_size);
        mva_var_background_hist->GetXaxis()->SetLabelSize(label_size);
        mva_var_background_hist->GetYaxis()->SetLabelSize(label_size);
        mva_var_background_hist->GetXaxis()->SetTitleOffset(1.1);
        mva_var_background_hist->GetYaxis()->SetTitleOffset(1.1);
        mva_var_background_hist->GetXaxis()->SetNdivisions(505);
        mva_var_background_hist->GetYaxis()->SetNdivisions(505);
        mva_var_background_hist->Scale(1.0 / mva_var_background_hist->Integral());
        double first_ymax = 1.05
                            * mva_var_background_hist->GetBinContent(mva_var_background_hist->GetMaximumBin());


        TH1D* mva_var_signal_hist = dynamic_cast<TH1D*>(
            signal.Filter(pidk_filter).Histo1D({"", "Signal", nbins, min, max}, mva_variables[i].c_str())->Clone()
        );

        mva_var_signal_hist->Scale(1.0 / mva_var_signal_hist->Integral());

        mva_var_signal_hist->GetYaxis()->SetTitle("1 / N");
        mva_var_signal_hist->SetMarkerColor(kBlack);
        mva_var_signal_hist->SetMarkerStyle(21);
        mva_var_signal_hist->SetMarkerSize(0.7);
        mva_var_signal_hist->SetFillStyle(3001);
        mva_var_signal_hist->SetLineColor(kBlue);
        mva_var_signal_hist->SetFillColor(kBlue);
        mva_var_signal_hist->GetXaxis()->SetTitle((label + "\\text{ (" + unit + ")}").c_str());
        mva_var_signal_hist->GetXaxis()->SetTitleSize(title_size);
        mva_var_signal_hist->GetYaxis()->SetTitleSize(title_size);
        mva_var_signal_hist->GetXaxis()->SetLabelSize(label_size);
        mva_var_signal_hist->GetYaxis()->SetLabelSize(label_size);
        mva_var_signal_hist->GetXaxis()->SetTitleOffset(1.1);
        mva_var_signal_hist->GetYaxis()->SetTitleOffset(1.1);
        mva_var_signal_hist->GetXaxis()->SetNdivisions(505);
        mva_var_signal_hist->GetYaxis()->SetNdivisions(505);
        double second_ymax = 1.05 * mva_var_signal_hist->GetBinContent(mva_var_signal_hist->GetMaximumBin());

        double ymax = first_ymax > second_ymax ? first_ymax : second_ymax;
        // std::cout << "1/ymax, ymax: " << ymax << ", " << 1.0 / ymax
        // << "\n";

        gPad->Modified();
        gPad->Update();
        gPad->SetLeftMargin(0.15);
        gPad->SetBottomMargin(0.20);

        mva_var_signal_hist->SetMaximum(ymax);
        mva_var_background_hist->SetMaximum(ymax);
        mva_var_signal_hist->Draw("HistF");
        mva_var_background_hist->Draw("HistF, SAME");

        gPad->BuildLegend(0.8, 0.5, 0.97, 0.7, "");
        mvavar_canvas->SetTitle(("Signal vs. Background " + mva_variables[i]).c_str());
        mvavar_canvas->SaveAs((canvas_dir + mva_variables[i] + "_signal_background_comparison_dist.tex").c_str()
        );
        mvavar_canvas->SaveAs((canvas_dir + mva_variables[i] + "_signal_background_comparison_dist.C").c_str());
        mvavar_canvas->SaveAs((canvas_dir + mva_variables[i] + "_signal_background_comparison_dist.pdf").c_str()
        );
    }
}

void background_rejection_vs_signal_efficiency(
    input_data generic_inputs,
    tmva_objects tmva_info,
    TCut signal_cut,
    TCut background_cut
)
{
    // Plot ROC curve of trained models

    generic_inputs._data_collection_option = 4;
    std::vector<std::vector<std::string>> data_properties, combined_data_properties, mc_properties,
        combined_mc_properties;
    collect_split_collated_data(
        generic_inputs,
        tmva_info,
        data_properties,
        combined_data_properties,
        mc_properties,
        combined_mc_properties
    );

    // generic_inputs._mc_ntuple_paths =
    // {generic_inputs._mc_ntuple_paths[0]};
    // generic_inputs._rd_ntuple_paths =
    // {generic_inputs._rd_ntuple_paths[0]};

    std::cout << "\n\nNumber of MC and data files collected: " << generic_inputs._mc_ntuple_paths.size()
              << ", " << generic_inputs._rd_ntuple_paths.size() << "\n";

    // ROOT::RDataFrame dataframe(generic_inputs.get_path(false, false),
    // generic_inputs._rd_ntuple_paths);

    // ROOT::RDataFrame montecarlo_df(generic_inputs.get_path(false, false),
    // generic_inputs._mc_ntuple_paths);

    std::cout << "Mass Cuts: " << std::string(signal_cut) << ", " << std::string(background_cut) << "\n";

    ROOT::RDF::RNode signal = ROOT::RDataFrame(generic_inputs.get_path(false, false), generic_inputs._mc_ntuple_paths)
                                  .Filter(std::string(signal_cut));
    ROOT::RDF::RNode background = ROOT::RDataFrame(
                                      generic_inputs.get_path(false, false),
                                      generic_inputs._rd_ntuple_paths
    )
                                      .Filter(std::string(background_cut));

    int signal_pre_cut_total = *(signal.Count());
    int background_pre_cut_total = *(background.Count());

    std::cout << "Signal and background pre filter counts: " << signal_pre_cut_total << ", "
              << background_pre_cut_total << "\n";

    std::string canvas_dir = generic_inputs.get_plot_directory() + "signal_background_plots/";
    std::filesystem::create_directories(canvas_dir.c_str());

    unsigned num_classifiers{(unsigned) tmva_info._trained_classifiers.size()};
    std::vector<std::vector<double>> signal_efficiencies(num_classifiers);
    std::vector<std::vector<double>> background_rejections(num_classifiers);
    int num_ticks{40};
    std::vector<double> mins = {-0.44, -0.4, -0.87, 0.0, 0, -0.4, -0.3, -1.29, 0.0};
    std::vector<double> maxes = {0.19, 0.22, 0.45, 1.0, 1.0, 1.03, 1.6, 1.17, 1.0};

    TCanvas* canvas = new TCanvas("", "Canvas for multigraph", 2560, 1440);
    TMultiGraph* multigraph = new TMultiGraph("", "ROC Curves;Signal Efficiency;Background Rejection");
    std::vector<int> colours(num_classifiers);

    int colour_counter{0};
    for (int i{0}; i < 49; i++)
    {
        if (colour_counter > (int) colours.size() - 1)
        {
            break;
        }
        if ((i > 1 && i < 10) || (i > 27 && i < 33) || (i == 38) || (i > 40))
        {
            colours[colour_counter] = i;
            colour_counter++;
        }

        if (i == 48)
        {
            i = 0;
        }
    }

    for (unsigned i{0}; i < num_classifiers; i++)
    {
        tmva_info._mva_name = tmva_info._trained_classifiers[i];
        std::cout << "Plotting " << tmva_info._mva_name << "\n";

        tmva_info._weights_file = "/afs/cern.ch/work/j/jhorswil/BDD_analysis/"
                                  "jhorswil_gitlab/input_output/b_selection/output_files/dataset/"
                                  "weights/b_mva_training_"
                                  + tmva_info._mva_name + ".weights.xml";

        ROOT::RDF::RNode applied_signal = apply_mva(tmva_info, signal, tmva_info._mva_name);
        ROOT::RDF::RNode applied_background = apply_mva(tmva_info, background, tmva_info._mva_name);

        // double min = *(applied_background.Min(tmva_info._mva_name.c_str()));
        // double max = *(applied_background.Max(tmva_info._mva_name.c_str()));
        double min = mins[i];
        double max = maxes[i];

        std::vector<double> cuts = prepare_cuts(min, max, num_ticks);

        std::cout << "Min and max for this classifier: " << min << ", " << max << "\n";
        // signal.Display(tmva_info._mva_name)->Print();

        signal_efficiencies[i] = std::vector<double>(num_ticks);
        background_rejections[i] = std::vector<double>(num_ticks);

        std::cout << "Cut strings, signal efficiencies, background "
                     "rejections:\n";
        for (int j{0}; j < num_ticks; j++)
        {
            std::string cut_string = tmva_info._mva_name + ">" + std::to_string(cuts[j]);
            std::cout << cut_string << ", ";

            signal_efficiencies[i][j] = (*(applied_signal.Filter(cut_string).Count()) * 1.0)
                                        / signal_pre_cut_total;
            background_rejections[i][j] = 1.0
                                          - ((*(applied_background.Filter(cut_string).Count()) * 1.0)
                                             / background_pre_cut_total);

            std::cout << signal_efficiencies[i][j] << ", " << background_rejections[i][j] << "\n";

            // signal_efficiencies[i][j] = (0.1 * i) + (0.1 * j);
            // background_rejections[i][j] = 1.0 - ((0.1 * i) + (0.1 * j));
        }

        TGraph* roc_curve = new TGraph(
            signal_efficiencies[i].size(),
            signal_efficiencies[i].data(),
            background_rejections[i].data()
        );

        roc_curve->SetName(tmva_info._mva_name.c_str());
        roc_curve->SetTitle(tmva_info._mva_name.c_str());
        roc_curve->SetLineWidth(2);
        roc_curve->SetMarkerColor(colours[i]);
        roc_curve->SetLineColor(colours[i]);

        // Drawing plots
        multigraph->Add(roc_curve);
    }

    multigraph->Draw("AC");
    // canvas->BuildLegend();
    gPad->BuildLegend(0.15, 0.33, 0.42, 0.88, "");
    canvas->SaveAs((canvas_dir + "roc_curve.tex").c_str());
    canvas->SaveAs((canvas_dir + "roc_curve.C").c_str());
    canvas->SaveAs((canvas_dir + "roc_curve.svg").c_str());

    delete multigraph;
    delete canvas;
}
