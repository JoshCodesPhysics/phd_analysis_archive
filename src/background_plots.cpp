#include "background_plots.h"

#include "generate_rooplot.h"
#include "signal_plot_toolkit.h"
#include "split_by_year_and_polarity.h"
#include "tmva_operations.h"

std::array<double, 4> outer_nonant_b0_mass(
    input_data& generic_inputs,
    tmva_objects tmva_info,
    ROOT::RDF::RNode& node,
    std::string& filter_string,
    std::string& nonant,
    bool high_fdchi2
)
{
    // Plot B0_(s) mass distributions in all of the outer nonants of
    // Ds and Dm mass cuts (sidebands)


    std::string fdchi2_string = high_fdchi2 ? "_high_fdchi2" : "_low_fdchi2";
    ROOT::RDF::RNode* new_node = new ROOT::RDF::RNode(node.Filter(filter_string));

    fit_objects
        fitted_objects = generate_and_fit_model(generic_inputs, tmva_info, "_" + nonant, new_node, false, true);

    int ymax{50};
    double mbh{max_bin_height(fitted_objects._roo_data_hist)};
    std::cout << "Max bin height: " << mbh << "\n";
    if (mbh > 50)
    {
        ymax = 100;
    }

    RooArgList* observable_and_yields = fitted_objects._observable_and_yields;

    RooAbsArg* to_be_replaced = observable_and_yields->at(1);
    RooAbsArg* replacement = fitted_objects._model->get_b0_cruijff_yield();

    std::array<double, 4> b0_bs_yields;
    fitted_objects._observable_and_yields->replace(*to_be_replaced, *replacement);

    b0_bs_yields[0] = calc_total_yield(fitted_objects, generic_inputs, 0);
    b0_bs_yields[1] = calc_total_yield_error(fitted_objects, generic_inputs, 0);

    to_be_replaced = fitted_objects._observable_and_yields->at(1);
    replacement = fitted_objects._model->get_bs_cruijff_yield();

    fitted_objects._observable_and_yields->replace(*to_be_replaced, *replacement);

    b0_bs_yields[2] = calc_total_yield(fitted_objects, generic_inputs, 0);
    b0_bs_yields[3] = calc_total_yield_error(fitted_objects, generic_inputs, 0);

    TCanvas* canvas = new TCanvas(("bfit_" + nonant).c_str(), ("bfit_" + nonant).c_str(), 2560, 1440);
    canvas->cd();

    generic_inputs._skip_residuals = true;

    plot_on_canvas(fitted_objects, ymax, generic_inputs, canvas, 0);  // Not charge split
    std::string plot_path{generic_inputs.get_plot_directory() + "bfit_" + nonant + fdchi2_string + ".tex"};
    std::string plot_path_root{generic_inputs.get_plot_directory() + "bfit_" + nonant + fdchi2_string + ".C"};

    canvas->SaveAs(plot_path.c_str());
    canvas->SaveAs(plot_path_root.c_str());

    delete fitted_objects._fit_result;
    delete fitted_objects._histogram;
    delete fitted_objects._roo_data_hist;

    delete canvas;
    return b0_bs_yields;
}

void fdchi2_histos(
    input_data generic_inputs,
    tmva_objects tmva_info,
    ROOT::RDF::RNode& fdchi2_node,
    std::vector<std::string> filters,
    std::vector<std::string> nonants
)
{
    // Plot candidates in bins of Z FDCHI2 for Dm and Ds

    fdchi2_node = fdchi2_node.Define(
        "Dm_FDCHI2_Z",
        "(z1_ORIVX_Z - Dm_ORIVX_Z)/sqrt((z1_ORIVX_ZERR * z1_ORIVX_ZERR) + "
        "(Dm_ORIVX_ZERR * Dm_ORIVX_ZERR))"
    );
    fdchi2_node = fdchi2_node.Define(
        "Ds_FDCHI2_Z",
        "(p1_ORIVX_Z - Ds_ORIVX_Z)/sqrt((p1_ORIVX_ZERR * p1_ORIVX_ZERR) + "
        "(Ds_ORIVX_ZERR * Ds_ORIVX_ZERR))"
    );

    int nbins{4};
    int fdchi2_width{2};

    std::vector<std::string> dm_bin_cuts(nbins);
    std::vector<std::string> ds_bin_cuts(nbins);
    std::vector<std::string> bin_count = {"first_bin", "second_bin", "third_bin", "fourth_bin"};

    int minimum{-1 * fdchi2_width};
    int increase = (2 * fdchi2_width) / nbins;

    for (int i{0}; i < nbins; i++)
    {
        dm_bin_cuts[i] = "Dm_FDCHI2_Z > " + std::to_string(minimum + (i * increase)) + " && Dm_FDCHI2_Z < "
                         + std::to_string((minimum + (increase * (i + 1))));
        ds_bin_cuts[i] = "Ds_FDCHI2_Z > " + std::to_string(minimum + (i * increase)) + " && Ds_FDCHI2_Z < "
                         + std::to_string((minimum + (increase * (i + 1))));
    }

    int num_nonants = (int) filters.size();
    std::vector<TH1D*> b0_dm_histograms(num_nonants);
    std::vector<TH1D*> b0_ds_histograms(num_nonants);
    std::vector<TH1D*> bs_dm_histograms(num_nonants);
    std::vector<TH1D*> bs_ds_histograms(num_nonants);

    double title_size{0.065};
    double label_size{0.06};
    gStyle->SetTitleSize(0.06, "xyz");
    gStyle->SetLabelSize(0.055, "xyz");

    for (int j{0}; j < num_nonants; j++)
    {
        std::string edited_nonant = nonants[j];
        boost::replace_all(edited_nonant, "_", " ");
        b0_dm_histograms[j] = new TH1D(
            ("B^0 \\ \\sigma_{FD_{z}}(D^{\\pm}) \\text{ " + edited_nonant + "}").c_str(),
            ("B^0 \\ \\sigma_{FD_{z}}(D^{\\pm}) \\text{ " + edited_nonant + "}").c_str(),
            nbins,
            -1.0 * fdchi2_width,
            fdchi2_width
        );

        b0_dm_histograms[j]->SetYTitle(("N(\\bar{B}^0 \\rightarrow "
                                        "K^{\\mp}K^{\\pm}\\pi^{\\mp}D^{\\pm})"));
        b0_dm_histograms[j]->SetXTitle(("\\sigma_{FD_{z}}(D^{\\pm})"));
        b0_dm_histograms[j]->GetXaxis()->SetTitleSize(title_size);
        b0_dm_histograms[j]->GetYaxis()->SetTitleSize(title_size);
        b0_dm_histograms[j]->GetXaxis()->SetLabelSize(label_size);
        b0_dm_histograms[j]->GetYaxis()->SetLabelSize(label_size);
        b0_dm_histograms[j]->GetXaxis()->SetTitleOffset(1.1);
        b0_dm_histograms[j]->GetYaxis()->SetTitleOffset(1.1);
        b0_dm_histograms[j]->GetXaxis()->SetNdivisions(505);
        b0_dm_histograms[j]->GetYaxis()->SetNdivisions(505);
        b0_dm_histograms[j]->SetStats(kFALSE);
        b0_dm_histograms[j]->SetLineWidth(2);
        b0_dm_histograms[j]->SetLineColor(kBlack);
        b0_dm_histograms[j]->SetFillColor(kBlue);
        b0_dm_histograms[j]->SetMinimum(0.0);

        b0_ds_histograms[j] = new TH1D(
            ("B^0 \\ \\sigma_{FD_{z}}(Ds) \\text{ " + edited_nonant + "}").c_str(),
            ("B^0 \\ \\sigma_{FD_{z}}(Ds) \\text{ " + edited_nonant + "}").c_str(),
            nbins,
            -1.0 * fdchi2_width,
            fdchi2_width
        );
        b0_ds_histograms[j]->SetYTitle(("N(\\bar{B}^0 \\rightarrow "
                                        "K^{\\mp}K^{\\pm}\\pi^{\\mp} D^{\\pm})"));
        b0_ds_histograms[j]->SetXTitle(("\\sigma_{FD_{z}}(D_{\\text{s}})"));
        b0_ds_histograms[j]->GetXaxis()->SetTitleSize(title_size);
        b0_ds_histograms[j]->GetYaxis()->SetTitleSize(title_size);
        b0_ds_histograms[j]->GetXaxis()->SetLabelSize(label_size);
        b0_ds_histograms[j]->GetYaxis()->SetLabelSize(label_size);
        b0_ds_histograms[j]->GetXaxis()->SetTitleOffset(1.1);
        b0_ds_histograms[j]->GetYaxis()->SetTitleOffset(1.1);
        b0_ds_histograms[j]->GetXaxis()->SetNdivisions(505);
        b0_ds_histograms[j]->GetYaxis()->SetNdivisions(505);
        b0_ds_histograms[j]->SetStats(kFALSE);
        b0_ds_histograms[j]->SetLineWidth(2);
        b0_ds_histograms[j]->SetLineColor(kBlack);
        b0_ds_histograms[j]->SetFillColor(kBlue);
        b0_ds_histograms[j]->SetMinimum(0.0);

        bs_dm_histograms[j] = new TH1D(
            ("B^0_{\\text{s}} \\ \\sigma_{FD_{z}}(Dm) \\text{ " + edited_nonant + "}").c_str(),
            ("B^0_{\\text{s}} \\ \\sigma_{FD_{z}}(Dm) \\text{ " + edited_nonant + "}").c_str(),
            nbins,
            -1.0 * fdchi2_width,
            fdchi2_width
        );
        bs_dm_histograms[j]->SetYTitle(("N(B^0_{\\text{s}} \\rightarrow "
                                        "K^{\\mp}K^{\\pm}\\pi^{\\mp}D^{\\pm})"));
        // "D_{\\text{s}}^{\\mp}K^{\\pm}\\pi^{\\mp}\\pi^{\\pm})"));
        bs_dm_histograms[j]->SetXTitle(("\\sigma_{FD_{z}}(D^{\\pm})"));
        bs_dm_histograms[j]->GetXaxis()->SetTitleSize(title_size);
        bs_dm_histograms[j]->GetYaxis()->SetTitleSize(title_size);
        bs_dm_histograms[j]->GetXaxis()->SetLabelSize(label_size);
        bs_dm_histograms[j]->GetYaxis()->SetLabelSize(label_size);
        bs_dm_histograms[j]->GetXaxis()->SetTitleOffset(1.1);
        bs_dm_histograms[j]->GetYaxis()->SetTitleOffset(1.1);
        bs_dm_histograms[j]->GetXaxis()->SetNdivisions(505);
        bs_dm_histograms[j]->GetYaxis()->SetNdivisions(505);
        bs_dm_histograms[j]->SetStats(kFALSE);
        bs_dm_histograms[j]->SetLineWidth(2);
        bs_dm_histograms[j]->SetLineColor(kBlack);
        bs_dm_histograms[j]->SetFillColor(kBlue);
        bs_dm_histograms[j]->SetMinimum(0.0);

        bs_ds_histograms[j] = new TH1D(
            ("B^0_{\\text{s}} \\ \\sigma_{FD_{z}}(Ds) \\text{ " + edited_nonant + "}").c_str(),
            ("B^0_{\\text{s}} \\ \\sigma_{FD_{z}}(Ds) \\text{ " + edited_nonant + "}").c_str(),
            nbins,
            -1.0 * fdchi2_width,
            fdchi2_width
        );
        bs_ds_histograms[j]->SetYTitle(("N(B^0_{\\text{s}} \\rightarrow "
                                        // "D_{\\text{s}}^{\\mp}K^{\\pm}\\pi^{\\mp}\\pi^{\\pm})"));
                                        "K^{\\mp}K^{\\pm}\\pi^{\\mp} D^{\\pm})"));
        bs_ds_histograms[j]->SetXTitle(("\\sigma_{FD_{z}}(D_{\\text{s}})"));
        bs_ds_histograms[j]->GetXaxis()->SetTitleSize(title_size);
        bs_ds_histograms[j]->GetYaxis()->SetTitleSize(title_size);
        bs_ds_histograms[j]->GetXaxis()->SetLabelSize(label_size);
        bs_ds_histograms[j]->GetYaxis()->SetLabelSize(label_size);
        bs_ds_histograms[j]->GetXaxis()->SetTitleOffset(1.1);
        bs_ds_histograms[j]->GetYaxis()->SetTitleOffset(1.1);
        bs_ds_histograms[j]->GetXaxis()->SetNdivisions(505);
        bs_ds_histograms[j]->GetYaxis()->SetNdivisions(505);
        bs_ds_histograms[j]->SetStats(kFALSE);
        bs_ds_histograms[j]->SetLineWidth(2);
        bs_ds_histograms[j]->SetLineColor(kBlack);
        bs_ds_histograms[j]->SetFillColor(kBlue);
        bs_ds_histograms[j]->SetMinimum(0.0);
    }

    int num_dm_fails{0};
    int num_ds_fails{0};
    std::vector<std::string> failed_fits = {};

    for (int j{0}; j < num_nonants; j++)
    {
        for (int i{0}; i < nbins; i++)
        {
            std::string dm_nonant_fdchi2_cut{dm_bin_cuts[i] + " && " + filters[j]};
            std::string ds_nonant_fdchi2_cut{ds_bin_cuts[i] + " && " + filters[j]};

            ROOT::RDF::RNode* new_dm_node = new ROOT::RDF::RNode(fdchi2_node.Filter(dm_nonant_fdchi2_cut));
            ROOT::RDF::RNode* new_ds_node = new ROOT::RDF::RNode(fdchi2_node.Filter(ds_nonant_fdchi2_cut));

            std::cout << "\nFitting under optimal selection and " << dm_nonant_fdchi2_cut << " (" << i << ", "
                      << j << ")...\n";

            std::string dm_addon{"dm_" + std::to_string(i * dm_bin_cuts.size() + j)};

            fit_objects dm_fitted_objects = generate_and_fit_model(
                generic_inputs,
                tmva_info,
                dm_addon,
                new_dm_node,
                false,
                true
            );

            if (dm_fitted_objects._fit_result->status() != 0)
            {
                num_dm_fails++;
                failed_fits.push_back(std::format("D+/- {} {}", nonants[j], dm_bin_cuts[i]));
            }

            std::cout << "\nFitting under optimal selection and " << ds_nonant_fdchi2_cut << "(" << i << ", "
                      << j << ")...\n";

            std::string ds_addon{"ds_" + std::to_string(i * ds_bin_cuts.size() + j)};

            fit_objects ds_fitted_objects = generate_and_fit_model(
                generic_inputs,
                tmva_info,
                ds_addon,
                new_ds_node,
                false,
                true
            );

            if (ds_fitted_objects._fit_result->status() != 0)
            {
                num_ds_fails++;
                failed_fits.push_back(std::format("Ds {} {}", nonants[j], ds_bin_cuts[i]));
            }

            // Set _signal_yield to B0 (default is Bs):

            dm_fitted_objects._observable_and_yields->replace(
                *(dm_fitted_objects._observable_and_yields->at(1)),
                *(dm_fitted_objects._model->get_b0_cruijff_yield())
            );
            ds_fitted_objects._observable_and_yields->replace(
                *(ds_fitted_objects._observable_and_yields->at(1)),
                *(ds_fitted_objects._model->get_b0_cruijff_yield())
            );

            b0_dm_histograms[j]->SetBinContent(i + 1, calc_total_yield(dm_fitted_objects, generic_inputs, 0));
            b0_dm_histograms[j]->SetBinError(i + 1, calc_total_yield_error(dm_fitted_objects, generic_inputs, 0));
            b0_ds_histograms[j]->SetBinContent(i + 1, calc_total_yield(ds_fitted_objects, generic_inputs, 0));
            b0_ds_histograms[j]->SetBinError(i + 1, calc_total_yield_error(ds_fitted_objects, generic_inputs, 0));

            std::cout << "B0 (Dm, Ds) corresponding signal yields: "
                      << b0_dm_histograms[j]->GetBinContent(i + 1) << " +/- "
                      << b0_dm_histograms[j]->GetBinError(i + 1) << ", "
                      << b0_ds_histograms[j]->GetBinContent(i + 1) << " +/- "
                      << b0_ds_histograms[j]->GetBinError(i + 1) << "\n";

            // Reset _signal_yield to Bs:
            dm_fitted_objects._observable_and_yields->replace(
                *(dm_fitted_objects._observable_and_yields->at(1)),
                *(dm_fitted_objects._model->get_bs_cruijff_yield())
            );
            ds_fitted_objects._observable_and_yields->replace(
                *(ds_fitted_objects._observable_and_yields->at(1)),
                *(ds_fitted_objects._model->get_bs_cruijff_yield())
            );

            bs_dm_histograms[j]->SetBinContent(i + 1, calc_total_yield(dm_fitted_objects, generic_inputs, 0));
            bs_dm_histograms[j]->SetBinError(i + 1, calc_total_yield_error(dm_fitted_objects, generic_inputs, 0));
            bs_ds_histograms[j]->SetBinContent(i + 1, calc_total_yield(ds_fitted_objects, generic_inputs, 0));
            bs_ds_histograms[j]->SetBinError(i + 1, calc_total_yield_error(ds_fitted_objects, generic_inputs, 0));

            std::cout << "Bs (Dm, Ds) corresponding signal yields: "
                      << bs_dm_histograms[j]->GetBinContent(i + 1) << " +/- "
                      << bs_dm_histograms[j]->GetBinError(i + 1) << ", "
                      << bs_ds_histograms[j]->GetBinContent(i + 1) << " +/- "
                      << bs_ds_histograms[j]->GetBinError(i + 1) << "\n";

            delete new_dm_node;
            delete new_ds_node;
            delete dm_fitted_objects._fit_result;
            delete dm_fitted_objects._histogram;
            delete dm_fitted_objects._roo_data_hist;
            delete ds_fitted_objects._fit_result;
            delete ds_fitted_objects._histogram;
            delete ds_fitted_objects._roo_data_hist;
        }

        TCanvas* b0_dm_canvas = new TCanvas(
            ("b0_" + nonants[j] + "_fdchi2_dm_canvas").c_str(),
            ("b0_" + nonants[j] + "fdchi2_dm_canvas").c_str(),
            2560,
            1440
        );
        b0_dm_canvas->cd();
        gPad->Modified();
        gPad->Update();
        gPad->SetLeftMargin(0.15);
        gPad->SetBottomMargin(0.15);
        b0_dm_histograms[j]->Draw();
        b0_dm_canvas->SaveAs(
            (generic_inputs.get_plot_directory() + "b0_" + nonants[j] + "_fdchi2_dm.tex").c_str()
        );
        b0_dm_canvas->SaveAs((generic_inputs.get_plot_directory() + "b0_" + nonants[j] + "_fdchi2_dm.C").c_str()
        );
        b0_dm_canvas->SaveAs(
            (generic_inputs.get_plot_directory() + "b0_" + nonants[j] + "_fdchi2_dm.pdf").c_str()
        );

        TCanvas* b0_ds_canvas = new TCanvas(
            ("b0_" + nonants[j] + "_fdchi2_ds_canvas").c_str(),
            ("b0_" + nonants[j] + "fdchi2_ds_canvas").c_str(),
            2560,
            1440
        );
        b0_ds_canvas->cd();
        gPad->Modified();
        gPad->Update();
        gPad->SetLeftMargin(0.15);
        gPad->SetBottomMargin(0.15);
        b0_ds_histograms[j]->Draw();
        b0_ds_canvas->SaveAs(
            (generic_inputs.get_plot_directory() + "b0_" + nonants[j] + "_fdchi2_ds.tex").c_str()
        );
        b0_ds_canvas->SaveAs((generic_inputs.get_plot_directory() + "b0_" + nonants[j] + "_fdchi2_ds.C").c_str()
        );
        b0_ds_canvas->SaveAs(
            (generic_inputs.get_plot_directory() + "b0_" + nonants[j] + "_fdchi2_ds.pdf").c_str()
        );

        TCanvas* bs_dm_canvas = new TCanvas(
            ("bs_" + nonants[j] + "_fdchi2_dm_canvas").c_str(),
            ("bs_" + nonants[j] + "fdchi2_dm_canvas").c_str(),
            2560,
            1440
        );
        bs_dm_canvas->cd();
        gPad->Modified();
        gPad->Update();
        gPad->SetLeftMargin(0.15);
        gPad->SetBottomMargin(0.15);
        bs_dm_histograms[j]->Draw();
        bs_dm_canvas->SaveAs(
            (generic_inputs.get_plot_directory() + "bs_" + nonants[j] + "_fdchi2_dm.tex").c_str()
        );
        bs_dm_canvas->SaveAs((generic_inputs.get_plot_directory() + "bs_" + nonants[j] + "_fdchi2_dm.C").c_str()
        );
        bs_dm_canvas->SaveAs(
            (generic_inputs.get_plot_directory() + "bs_" + nonants[j] + "_fdchi2_dm.pdf").c_str()
        );

        TCanvas* bs_ds_canvas = new TCanvas(
            ("bs_" + nonants[j] + "_fdchi2_ds_canvas").c_str(),
            (generic_inputs.get_plot_directory() + "bs_" + nonants[j] + "fdchi2_ds_canvas").c_str(),
            2560,
            1440
        );
        bs_ds_canvas->cd();
        gPad->Modified();
        gPad->Update();
        gPad->SetLeftMargin(0.15);
        gPad->SetBottomMargin(0.15);
        bs_ds_histograms[j]->Draw();
        bs_ds_canvas->SaveAs(
            (generic_inputs.get_plot_directory() + "bs_" + nonants[j] + "_fdchi2_ds.tex").c_str()
        );
        bs_ds_canvas->SaveAs((generic_inputs.get_plot_directory() + "bs_" + nonants[j] + "_fdchi2_ds.C").c_str()
        );
        bs_ds_canvas->SaveAs(
            (generic_inputs.get_plot_directory() + "bs_" + nonants[j] + "_fdchi2_ds.pdf").c_str()
        );

        delete b0_dm_histograms[j];
        delete b0_ds_histograms[j];
        delete bs_dm_histograms[j];
        delete bs_ds_histograms[j];
    }

    std::cout << "\nFailed D+/- and Ds fit counts: " << num_dm_fails << ", " << num_ds_fails << "\n";
    std::cout << "Fits failed for: \n";
    for (std::string fail : failed_fits)
    {
        std::cout << fail << "\n";
    }
}

void background_studies(input_data generic_inputs, tmva_objects tmva_info)
{
    // Plotting daughter particle (D+/- and Ds) 2D mass distributions and
    // the B mass in the daughter particle sidebands, for the ANA note and
    // also to probe for charmless background and charmless combinatorial.

    // Ds_M,m,m_{KK\pi},MeV/c^{2},150,1904,2034,5000
    // Dm_M,m,m_{K\pi\pi},MeV/c^{2},150,1804,1934,5000

    int nbins = 150;
    generic_inputs._mc_or_rd = false;

    double dpm_min = 1804;
    double dpm_max = 1934;
    // double dpm_low_cut = 1854;
    // double dpm_high_cut = 1884;
    double dpm_low_cut = 1840;
    double dpm_high_cut = 1898;
    double ds_min = 1904;
    double ds_max = 2034;
    double ds_low_cut = 1936;
    double ds_high_cut = 2000;

    TH2D* daughter_mass = new TH2D(
        "dm_ds_mass",
        "D^{\\pm} \\text{ Mass vs. } D^{\\mp}_s \\text{ Mass};"
        "m_{\\text{D}^{\\pm}}; m_{\\text{D}^{\\mp}_s}",
        nbins,
        dpm_min,
        dpm_max,
        nbins,
        ds_min,
        ds_max
    );

    collect_all_ntuple_paths(generic_inputs, tmva_info);

    std::string selection_except_dmass_and_fdchi2 = "B0_DTF_CHI2 > 0 && B0_IPCHI2_OWNPV < 15 && "
                                                    "(B0_L0HadronDecision_TOS == 1 || B0_L0Global_TIS == 1) && "
                                                    "(B0_Hlt1TrackAllL0Decision_TOS == 1 || B0_Hlt1TrackMVADecision_TOS == 1)"
                                                    " && (B0_Hlt2Topo2BodyDecision_TOS == 1 || "
                                                    "B0_Hlt2Topo3BodyDecision_TOS == 1 || "
                                                    "B0_Hlt2Topo4BodyDecision_TOS == 1 || "
                                                    "B0_Hlt2Topo2BodyBBDTDecision_TOS == 1 || "
                                                    "B0_Hlt2Topo3BodyBBDTDecision_TOS == 1 || "
                                                    "B0_Hlt2Topo4BodyBBDTDecision_TOS == 1) && "
                                                    "z1_PIDK > 7 && z2_PIDK < 0 && "
                                                    "z3_PIDK < 0 && p1_PIDK > 7 && p2_PIDK > 7 && p3_PIDK < 0";

    std::string high_fdchi2_cutoff{"2"};
    std::string low_fdchi2_cutoff{"2"};
    std::string selection_except_dmass_high_fdchi2 = selection_except_dmass_and_fdchi2
                                                     + " && ((z1_ORIVX_Z - Dm_ORIVX_Z)/sqrt((z1_ORIVX_ZERR * z1_ORIVX_ZERR) + "
                                                       "(Dm_ORIVX_ZERR * Dm_ORIVX_ZERR)) > "
                                                     + high_fdchi2_cutoff
                                                     + ")"
                                                       "&& ((p1_ORIVX_Z - Ds_ORIVX_Z)/sqrt((p1_ORIVX_ZERR * p1_ORIVX_ZERR) + "
                                                       "(Ds_ORIVX_ZERR * Ds_ORIVX_ZERR)) > "
                                                     + high_fdchi2_cutoff + ")";

    std::string
        selection_except_dmass_low_fdchi2 = selection_except_dmass_and_fdchi2
                                            + " && ((z1_ORIVX_Z - Dm_ORIVX_Z)/sqrt((z1_ORIVX_ZERR * z1_ORIVX_ZERR) + "
                                              "(Dm_ORIVX_ZERR * Dm_ORIVX_ZERR)) < "
                                            + low_fdchi2_cutoff
                                            + ")"
                                              "&& ((p1_ORIVX_Z - Ds_ORIVX_Z)/sqrt((p1_ORIVX_ZERR * p1_ORIVX_ZERR) + "
                                              "(Ds_ORIVX_ZERR * Ds_ORIVX_ZERR)) < "
                                            + low_fdchi2_cutoff + ") &&"
                                            + " ((z1_ORIVX_Z - Dm_ORIVX_Z)/sqrt((z1_ORIVX_ZERR * z1_ORIVX_ZERR) + "
                                              "(Dm_ORIVX_ZERR * Dm_ORIVX_ZERR)) > -"
                                            + low_fdchi2_cutoff
                                            + ")"
                                              "&& ((p1_ORIVX_Z - Ds_ORIVX_Z)/sqrt((p1_ORIVX_ZERR * p1_ORIVX_ZERR) + "
                                              "(Ds_ORIVX_ZERR * Ds_ORIVX_ZERR)) > -"
                                            + low_fdchi2_cutoff + ")";

    std::vector<std::string> filters = {
        "Ds_M > 2000 && Dm_M < 1898 && Dm_M > 1840",
        "Ds_M < 1936 && Dm_M < 1898 && Dm_M > 1840",
        "Dm_M > 1898 && Ds_M < 2000 && Ds_M > 1936",
        "Dm_M < 1840 && Ds_M < 2000 && Ds_M > 1936",
        "Dm_M > 1898 && Ds_M > 2000",
        "Dm_M < 1840 && Ds_M > 2000",
        "Dm_M > 1898 && Ds_M < 1936",
        "Dm_M < 1840 && Ds_M < 1936"
    };

    std::vector<std::string> nonants = {
        "top_middle",
        "bottom_middle",
        "middle_right",
        "middle_left",
        "top_right",
        "top_left",
        "bottom_right",
        "bottom_left"
    };

    ROOT::RDF::RNode no_fdchi2_cut_node = generate_node(generic_inputs, tmva_info)
                                              .Filter(selection_except_dmass_and_fdchi2);
    ROOT::RDF::RNode high_fdchi2_cut_node = generate_node(generic_inputs, tmva_info)
                                                .Filter(selection_except_dmass_high_fdchi2);
    ROOT::RDF::RNode low_fdchi2_cut_node = generate_node(generic_inputs, tmva_info)
                                               .Filter(selection_except_dmass_low_fdchi2);

    // fdchi2_histos(generic_inputs, tmva_info, no_fdchi2_cut_node, filters,
    // nonants);

    // Note exit statement here for reducing runtime. Remove if you want the
    // mass dist fits (as well as the fdchi2 histograms made above)
    std::vector<int> low_fdchi2_b0_counts(filters.size());
    std::vector<int> low_fdchi2_b0_count_errs(filters.size());
    std::vector<int> low_fdchi2_bs_counts(filters.size());
    std::vector<int> low_fdchi2_bs_count_errs(filters.size());

    // std::vector<int> high_fdchi2_counts(filters.size());
    for (unsigned i{0}; i < filters.size(); i++)
    {
        // high_fdchi2_counts[i] =
        outer_nonant_b0_mass(generic_inputs, tmva_info, high_fdchi2_cut_node, filters[i], nonants[i], true);
        std::array<double, 4> b0_bs_yields = outer_nonant_b0_mass(
            generic_inputs,
            tmva_info,
            low_fdchi2_cut_node,
            filters[i],
            nonants[i],
            false
        );
        low_fdchi2_b0_counts[i] = b0_bs_yields[0];
        low_fdchi2_b0_count_errs[i] = b0_bs_yields[1];
        low_fdchi2_bs_counts[i] = b0_bs_yields[2];
        low_fdchi2_bs_count_errs[i] = b0_bs_yields[3];
    }


    for (unsigned i{0}; i < filters.size(); i++)
    {
        std::cout << nonants[i] << " low fdchi2 B0 count and 2.5 percent value: " << low_fdchi2_b0_counts[i]
                  << " +/- " << low_fdchi2_b0_count_errs[i] << ", " << 0.025 * low_fdchi2_b0_counts[i]
                  << " +/- " << 0.025 * low_fdchi2_b0_count_errs[i] << "\n";
        std::cout << nonants[i] << " low fdchi2 Bs count and 2.5 percent value: " << low_fdchi2_bs_counts[i]
                  << " +/- " << low_fdchi2_bs_count_errs[i] << ", " << 0.025 * low_fdchi2_bs_counts[i]
                  << " +/- " << 0.025 * low_fdchi2_bs_count_errs[i] << "\n";
    }

    std::vector<std::string> filter_labels = {
        "m(D_{\\text{s}}) > 2000,\\ 1840 < m(D^{\\pm}) < 1898",
        "m(D_{\\text{s}}) < 1936 \\ 1840 < m(D^{\\pm}) < 1898",
        "m(D^{\\pm}) > 1898, \\ 1936 < m(D_{\\text{s}}) < 2000",
        "m(D^{\\pm}) < 1840, \\ 1936 < m(D_{\\text{s}}) < 2000",
        "m(D^{\\pm}) > 1898, \\ m(D_{\\text{s}}) > 2000",
        "m(D^{\\pm}) < 1840, \\ m(D_{\\text{s}}) > 2000",
        "m(D^{\\pm}) > 1898, \\ m(D_{\\text{s}}) < 1936",
        "m(D^{\\pm}) < 1840$, $m(D^{\\pm}) < 1936"
    };

    for (unsigned i{0}; i < filters.size(); i++)
    {
        std::cout << "$" << filter_labels[i] << "$ MeV & $" << 0.025 * low_fdchi2_b0_counts[i] << " \\pm "
                  << 0.025 * low_fdchi2_b0_count_errs[i] << "$ & $" << 0.025 * low_fdchi2_bs_counts[i]
                  << " \\pm " << 0.025 * low_fdchi2_bs_count_errs[i] << " $ \\\\ \n";
    }

    std::vector<double> dplusminus_mass = *(no_fdchi2_cut_node.Take<double>("Dm_M"));
    std::vector<double> ds_mass = *(no_fdchi2_cut_node.Take<double>("Ds_M"));

    for (unsigned i{0}; i < dplusminus_mass.size(); i++)
    {
        daughter_mass->Fill(dplusminus_mass[i], ds_mass[i]);
    }

    TCanvas* canvas = new TCanvas("dm_ds_canvas", "dm_ds_canvas", 2560, 1440);

    canvas->cd();
    daughter_mass->SetLineWidth(2);
    daughter_mass->Draw("COLZ");

    canvas->Modified();
    canvas->Update();

    double min_x, min_y, max_x, max_y;
    canvas->GetRange(min_x, min_y, max_x, max_y);
    min_x = daughter_mass->GetXaxis()->GetBinLowEdge(1);
    min_y = daughter_mass->GetYaxis()->GetBinLowEdge(1);
    max_x = daughter_mass->GetXaxis()->GetBinUpEdge(nbins);
    max_y = daughter_mass->GetYaxis()->GetBinUpEdge(nbins);

    double low_dplusminus_value = fabs(dpm_low_cut - dpm_min) / (dpm_max - dpm_min) * fabs(max_x - min_x)
                                  + min_x;
    double high_dplusminus_value = fabs(dpm_high_cut - dpm_min) / (dpm_max - dpm_min) * fabs(max_x - min_x)
                                   + min_x;

    double low_ds_value = fabs(ds_low_cut - ds_min) / (ds_max - ds_min) * fabs(max_y - min_y) + min_y;
    double high_ds_value = fabs(ds_high_cut - ds_min) / (ds_max - ds_min) * fabs(max_y - min_y) + min_y;

    TLine t(low_dplusminus_value, min_y, low_dplusminus_value, max_y);
    TLine t2(min_x, low_ds_value, max_x, low_ds_value);
    TLine t3(high_dplusminus_value, min_y, high_dplusminus_value, max_y);
    TLine t4(min_x, high_ds_value, max_x, high_ds_value);

    t.SetLineWidth(3);
    t.Draw();
    t2.SetLineWidth(3);
    t2.Draw();
    t3.SetLineWidth(3);
    t3.Draw();
    t4.SetLineWidth(3);
    t4.Draw();

    canvas->SaveAs((generic_inputs.get_plot_directory() + "dm_ds_mass.tex").c_str());
    canvas->SaveAs((generic_inputs.get_plot_directory() + "dm_ds_mass.C").c_str());
}

void track_background_plot(
    input_data generic_inputs,
    tmva_objects tmva_info,
    std::vector<std::string> templates,
    std::vector<std::string> xlabels,
    std::vector<std::string> filenames
)
{
    // Boilerplate code for plotting exchanged/swapped tracks

    collect_all_ntuple_paths(generic_inputs, tmva_info);
    std::vector<std::string> files = generic_inputs._mc_or_rd ? generic_inputs._mc_ntuple_paths
                                                              : generic_inputs._rd_ntuple_paths;

    ROOT::RDataFrame rdf(generic_inputs._decay_tree, files);

    std::vector<std::string> energies;
    std::vector<std::string> momenta;

    for (std::string temp : templates)
    {
        std::string energy = temp;
        boost::replace_all(energy, "£", "E");
        energies.push_back(energy);

        std::string momentum{"("};
        for (std::string axis : {"X", "Y", "Z"})
        {
            std::string moment = temp;
            boost::replace_all(moment, "£", axis);
            momentum += "( " + moment + " * " + moment + ") + ";
        }
        momentum.erase(momentum.size() - 3, momentum.size() - 1);
        momentum += ")";
        momenta.push_back(momentum);
    }

    for (unsigned i{0}; i < momenta.size(); i++)
    {
        std::string mass = "sqrt( (" + energies[i] + " * " + energies[i] + " ) - ( " + momenta[i] + "))";
        std::cout << "Mass " << i << ":\n" << mass << "\n";
        std::string branch{"mass" + std::to_string(i)};

        auto hist = rdf.Define(branch.c_str(), mass.c_str()).Histo1D(branch.c_str());
        hist->GetXaxis()->SetTitle(xlabels[i].c_str());
        hist->SetLineWidth(3.0);
        hist->SetStats(0);

        TCanvas* canvas = new TCanvas(branch.c_str(), branch.c_str(), 2560, 1440);
        canvas->cd();
        hist->Draw();
        canvas->SaveAs((generic_inputs.get_plot_directory() + filenames[i] + ".tex").c_str());
        canvas->SaveAs((generic_inputs.get_plot_directory() + filenames[i] + ".C").c_str());
        delete canvas;
    }
}

void exchanged_track_background(input_data generic_inputs, tmva_objects tmva_info)
{
    // Plotting mass distributions of Ds -> Kpi and D -> KKpipi

    std::string ds_template{"(p1_P£ + p3_P£)"};
    std::string alt_ds_template{"(p2_P£ + p3_P£)"};
    std::string dm_template{"(p2_P£ + z1_P£ + z2_P£ + z3_P£)"};
    std::string alt_dm_template{"(p1_P£ + z1_P£ + z2_P£ + z3_P£)"};

    std::vector<std::string> templates{ds_template, alt_ds_template, dm_template, alt_dm_template};


    std::cout << "Plotting exchanged kaon track (Ds,D -> KPi,KKPiPi) for "
              << (generic_inputs._mc_or_rd ? "MC\n" : "data\n");

    std::vector<std::string> xlabels{
        "m(D_{\\text{s}} \\rightarrow K_{1,D_{\\text{s}}} \\pi_{D_{\\text{s}}})",
        "m(D_{\\text{s}} \\rightarrow K_{2,D_{\\text{s}}} \\pi_{D_{\\text{s}}})",
        "m(D \\rightarrow K_{2,D_{\\text{s}}} K_{D} \\pi_{1,D} \\pi_{2,D})",
        "m(D \\rightarrow K_{1,D_{\\text{s}}} K_{D} \\pi_{1,D} \\pi_{2,D})"
    };
    std::vector<std::string> filenames{
        "ds_mass_exchanged_p2",
        "ds_mass_exchanged_p1",
        "dm_mass_exchanged_p2",
        "dm_mass_exchanged_p1"
    };

    track_background_plot(generic_inputs, tmva_info, templates, xlabels, filenames);
}

void swapped_track_background(input_data generic_inputs, tmva_objects tmva_info)
{
    // Plotting mass distributions of Ds -> Kpi and D -> KKpipi

    std::string ds_template{"(z1_P£ + p2_P£ + p3_P£)"};
    std::string alt_ds_template{"(p1_P£ + z1_P£ + p3_P£)"};
    std::string dm_template{"(p1_P£ + z2_P£ + z3_P£)"};
    std::string alt_dm_template{"(p2_P£ + z2_P£ + z3_P£)"};

    std::vector<std::string> templates{ds_template, alt_ds_template, dm_template, alt_dm_template};

    std::cout << "Plotting swapped kaon track (Ds,D -> K<-K<-Pi-,->K Pi "
                 "Pi) for "
              << (generic_inputs._mc_or_rd ? "MC\n" : "data\n");

    // Finish
    std::vector<std::string> xlabels{
        "m(D_{\\text{s}} \\rightarrow K_{D} K_{2,D_{\\text{s}}} "
        "\\pi_{D_{\\text{s}}})",
        "m(D_{\\text{s}} \\rightarrow K_{1,D_{\\text{s}}} K_{D} "
        "\\pi_{D_{\\text{s}}})",
        "m(D \\rightarrow K_{1,D_{\\text{s}}} \\pi_{1,D} \\pi_{2,D})",
        "m(D \\rightarrow K_{2,D_{\\text{s}}} \\pi_{1,D} \\pi_{2,D})"
    };
    std::vector<std::string> filenames{
        "ds_mass_swapped_p1",
        "ds_mass_swapped_p2",
        "dm_mass_swapped_p1",
        "dm_mass_swapped_p2"
    };

    track_background_plot(generic_inputs, tmva_info, templates, xlabels, filenames);
}
