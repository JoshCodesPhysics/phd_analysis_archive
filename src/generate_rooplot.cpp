#include "generate_rooplot.h"

#include "BinnedSPlot.h"
#include "ExtendedCruijff.h"
#include "general_model.h"
#include "meson_models.h"
#include "PullPlots.h"
#include "RooHILLdini.h"
#include "RooHORNSdini.h"
#include "ShapeProvider.h"
#include "signal_plot_toolkit.h"
#include "tmva_objects.h"
#include "utils.h"

using namespace ROOT::RDF;

RooPlot* generate_frame(fit_objects fitted_objects, input_data generic_inputs)
{
    // Generate rooplot frame and plot RooDataHist on said frame

    std::string data_type_string = generate_data_type(generic_inputs);
    std::string data_type_component = " (" + data_type_string + ") ";

    RooRealVar* observable = dynamic_cast<RooRealVar*>(fitted_objects._observable_and_yields->at(0));
    std::string observable_component = generic_inputs.get_observable_strings()[0];
    std::string frame_title = observable_component + " Distribution" + data_type_component;

    // Generating roofit frame
    RooPlot* main_frame = observable->frame(RooFit::Title(frame_title.c_str()));

    int number_of_bins = std::stoi(generic_inputs.get_observable_strings()[4]);

    // Plotting histogram, pdf and optional gaussian components
    fitted_objects._roo_data_hist->plotOn(main_frame, RooFit::Name("Data"), RooFit::Binning(number_of_bins));

    return main_frame;
}

void plot_on_frame(fit_objects fitted_objects, input_data generic_inputs, RooPlot* main_frame)
{
    // This function plots the total pdf on the rooplot frame

    // Plot both Gaussian components
    RooAddPdf* total_pdf = fitted_objects._model->get_total_model();

    total_pdf->Print();
    // Plot combinatorial if RD

    if (!generic_inputs._mc_or_rd)
    {
        total_pdf->plotOn(
            main_frame,
            RooFit::Name("Combinatorial"),
            RooFit::Components(fitted_objects._model->get_combinatorial_background()->GetName()),
            RooFit::LineColor(kMagenta),
            RooFit::LineStyle(4)
        );
    }

    if (generic_inputs.get_fit_d_or_b())
    {
        total_pdf->plotOn(
            main_frame,
            RooFit::Name("Gaussian1"),
            RooFit::Components(fitted_objects._model->get_gaussian(true)->GetName()),
            RooFit::LineColor(kRed),
            RooFit::LineStyle(kDashed)
        );

        total_pdf->plotOn(
            main_frame,
            RooFit::Name("Gaussian2"),
            RooFit::Components(fitted_objects._model->get_gaussian(false)->GetName()),
            RooFit::LineColor(kGreen),
            RooFit::LineStyle(kDashed)
        );
    }
    else
    {
        fitted_objects._model->get_cruijff(true)->SetName("b0cruijff");
        fitted_objects._model->get_cruijff(false)->SetName("bscruijff");

        total_pdf->plotOn(
            main_frame,
            RooFit::Name("B0Cruijff"),
            RooFit::Components("b0cruijff"),
            RooFit::LineColor(kRed),
	    RooFit::LineStyle(2)
        );

        if (!generic_inputs._mc_or_rd)
        {
            total_pdf->plotOn(
                main_frame,
                RooFit::Name("BsCruijff"),
                RooFit::Components("bscruijff"),
                RooFit::LineColor(kGreen),
                RooFit::LineStyle(3)
            );

            fitted_objects._model->get_b0_hilldini()->SetName("b0hilldini");
            total_pdf->plotOn(
                main_frame,
                RooFit::Name("B0Hilldini"),
                RooFit::Components("b0hilldini"),
                RooFit::LineColor(kBlack),
                RooFit::LineStyle(5)
            );
        }
    }

    total_pdf->plotOn(main_frame, RooFit::Name("Total"), RooFit::LineStyle(1));

    int number_of_bins = std::stoi(generic_inputs.get_observable_strings()[4]);

    fitted_objects._roo_data_hist->plotOn(main_frame, RooFit::Name("Data"), RooFit::Binning(number_of_bins));
}

void draw_first_pad(input_data generic_inputs, int ymax, TCanvas* canvas, RooPlot* main_frame, int no_split_or_positive_negative)
{
    // This function plots the first pad on the selected canvas,
    // which contains the observable distribution and legend.

    canvas->cd();
    canvas->SetBottomMargin(0.5);
    // gPad->SetLeftMargin(0.2);
    // gPad->SetBottomMargin(0.99);

    TPad* tpad0 = new TPad("tpad0", "tpad0", 0., 0., 1.0, 1.0);
    // Making e x t r a sure we get logy
    if (!generic_inputs._skip_residuals)
    {
        canvas->SetLogy();
        gPad->SetLogy();
        tpad0->SetLogy();
    }

    tpad0->SetLeftMargin(0.2);
    tpad0->Draw();
    tpad0->cd();
    canvas->Update();

    main_frame->GetXaxis()->SetTitle("");
    main_frame->GetXaxis()->SetNdivisions(505);
    main_frame->GetYaxis()->SetNdivisions(505);
    main_frame->GetXaxis()->SetTitleOffset(0.755);
    main_frame->GetYaxis()->SetLabelSize(0.055);
    main_frame->GetYaxis()->SetTitleSize(0.06);
    main_frame->GetYaxis()->SetTitleOffset(0.83);
    main_frame->GetYaxis()->SetTitle("\\text{Candidates }/\\text{ }(2\\text{ MeV}/c^2)");

    main_frame->Draw(); // draw the RooPlot first
    
    // Force axis update before overlaying a custom axis
    gPad->SetTicks(1);
    gPad->Update();

    gStyle->SetPadTickY(1);


    if (generic_inputs._skip_residuals || generic_inputs._default_skip_residuals)
    {

      std::string xlabel = "m(D^{\\mp}_{s}D^{\\pm}})\\text{ [MeV}/c^2]";
      if (no_split_or_positive_negative == 1)
      {
          xlabel = "m(D^{+}_{s}D^{-})\\text{ [MeV}/c^2]";
      }
      else if (no_split_or_positive_negative == 2)
      {
          xlabel = "m(D^{-}_{s}D^{+})\\text{ [MeV}/c^2]";
      }
      main_frame->GetYaxis()->SetTitleOffset(1.13);
      main_frame->GetYaxis()->SetLabelSize(0.05);
      main_frame->GetYaxis()->SetTitleSize(0.045);
      main_frame->GetXaxis()->SetLabelSize(0.05);
      main_frame->GetXaxis()->SetTitleSize(0.05);
      main_frame->GetXaxis()->SetTitleOffset(1.16);
      main_frame->GetXaxis()->SetTitle(xlabel.c_str());
      main_frame->GetXaxis()->SetNdivisions(505);

      tpad0->SetBottomMargin(0.2);
      tpad0->SetLeftMargin(0.2);
      tpad0->Draw();
      tpad0->cd();
      canvas->Update();
    }

    main_frame->SetMinimum(1);
    main_frame->SetMaximum(ymax);

    TText* txt = new TText(2, 100, "LHCb preliminary");
    txt->SetTextSize(0.04);
    txt->SetTextColor(kBlack);
    // main_frame->addObject(txt);

    main_frame->Draw();
    canvas->Update();

    // Overlay "LHCb" and "9 fb^{-1}" as text in upper-left corner
    TLatex* label = new TLatex();
    label->SetNDC();                  // use normalized (0–1) coordinates
    label->SetTextFont(42);           // standard font
    label->SetTextSize(0.05);         // adjust size as needed
    label->SetTextAlign(13);          // left-align, bottom-baseline
    
    // Draw LHCb label
    label->DrawLatex(0.22, 0.88, "LHCb");
    // Draw luminosity below
    label->DrawLatex(0.22, 0.82, "9\\text{fb}^{-1}");

    // Generating plot legend
    TLegend* leg = new TLegend(0.575, 0.625, 0.91, 0.875);
    if (generic_inputs._skip_residuals || generic_inputs._default_skip_residuals)
    {
        // leg = new TLegend(0.6, 0.65, 0.9, 0.9);
    }

    if (generic_inputs._mc_or_rd)
    {
        leg->AddEntry("Total", "B^{0} \\rightarrow D_{s}^{+} D^{-}", "ll");
    }
    else
    {
        std::string b0_cruijff_string = "B^{0} \\rightarrow D_{s}^{\\mp} D^{\\pm}";
        std::string bs_cruijff_string = "B^{0}_{s} \\rightarrow D_{s}^{\\pm} D^{\\mp}";
	std::string b0_hilldini_string = 
                    "B^{0} \\rightarrow D_{s}^{*\\pm}"
                    "(\\rightarrow \\gamma D_{s}^{\\pm}) D^{\\mp}";
        leg->AddEntry("Data", "Data", "l");
        leg->AddEntry("Total", "Total model", "l");
        if (no_split_or_positive_negative == 1)
        {
            b0_cruijff_string = "B^{0} \\rightarrow D_{s}^{+} D^{-}";
            bs_cruijff_string = "\\bar{B}^{0}_{s} \\rightarrow D_{s}^{+} D^{-}";
            b0_hilldini_string = 
                    "B^{0} \\rightarrow D_{s}^{*+}"
                    "(\\rightarrow \\gamma D_{s}^{+}) D^{-}";
        }
        else if (no_split_or_positive_negative == 2)
        {
            b0_cruijff_string = "\\bar{B}^{0} \\rightarrow D_{s}^{-} D^{+}";
            bs_cruijff_string = "B^{0}_{s} \\rightarrow D_{s}^{-} D^{+}";
            b0_hilldini_string = 
                    "\\bar{B}^{0} \\rightarrow D_{s}^{*-}"
                    "(\\rightarrow \\gamma D_{s}^{-}) D^{+}";
        }
        if (generic_inputs.get_fit_d_or_b())
        {
            leg->AddEntry("Gaussian1", "Gaussian 1", "l");
            leg->AddEntry("Gaussian2", "Gaussian 2", "l");
        }
        else
        {
            leg->AddEntry("B0Cruijff", b0_cruijff_string.c_str(), "l");
            leg->AddEntry("BsCruijff", bs_cruijff_string.c_str(), "l");
            if (!generic_inputs._skip_residuals)
            {
                leg->AddEntry(
                    "B0Hilldini",
		    b0_hilldini_string.c_str(),
                    "l"
                );
            }
        }
        leg->AddEntry("Combinatorial", "Combinatorial", "l");
    }
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->Draw("sames");

    canvas->Update();
}

void draw_second_pad(
    fit_objects fitted_objects,
    input_data generic_inputs,
    RooPlot* main_frame,
    TCanvas* canvas,
    int no_split_or_positive_negative
)
{
    // This function generates a plot of residuals and a second pad
    // to contain it, and then draws this pad on the canvas.
    // The modified canvas is then returned.

    // -------------------- Constructing residuals plot ------------------- //

    if (generic_inputs._skip_residuals || generic_inputs._default_skip_residuals)
    {
        return;
    }
    canvas->cd();
    std::vector<std::string> observable_strings = generic_inputs.get_observable_strings();

    // Generate a histogram including the residual values of the fit curve
    // when compared to the data
    RooHist* residuals = main_frame->residHist();

    RooRealVar* observable = dynamic_cast<RooRealVar*>(fitted_objects._observable_and_yields->at(0));

    // Use second frame to draw the residuals distribution and add it to
    // the frame
    RooPlot* residual_frame = observable->frame(RooFit::Title("Residual Distribution"));
    residual_frame->addPlotable(residuals, "P");

    // Generate a histogram with the pull distances of the fit curve when
    // compared to the data
    RooHist* pull_distances = main_frame->pullHist();

    // Generate a new frame to draw the pull distribution and add it to the
    // frame
    RooPlot* pull_frame = observable->frame(RooFit::Title(" "));
    pull_frame->addPlotable(pull_distances, "P");
    // Populate pull distance histogram
    Double_t x_coord, y_coord;

    TH1D* pull_hist = new TH1D("pull_hist", "pull_hist", 50, -5, 5);

    int number_of_bins = std::stoi(observable_strings[4]);

    for (int i{0}; i < number_of_bins; i++)
    {
        pull_distances->GetPoint(i, x_coord, y_coord);
        pull_hist->Fill(y_coord);
    }

    // Generate second pad
    TPad* tpad1 = new TPad("tpad1", "tpad1", 0.0, 0.0, 1., 0.17);

    tpad1->SetTopMargin(0.001);
    tpad1->SetBottomMargin(0.65);
    tpad1->SetLeftMargin(0.2);
    tpad1->Draw();
    tpad1->cd();
    canvas->Update();

    std::string xlabel = "m(D^{\\mp}_{s}D^{\\pm})\\text{ [MeV}/c^2]";
    if (no_split_or_positive_negative == 1)
    {
        xlabel = "m(D^{+}_{s}D^{-})\\text{ [MeV}/c^2]";
    }
    else if (no_split_or_positive_negative == 2)
    {
        xlabel = "m(D^{-}_{s}D^{+})\\text{ [MeV}/c^2]";
    }

    // Dimensions of pull frame
    pull_frame->GetXaxis()->SetTitle(xlabel.c_str());
    pull_frame->GetXaxis()->SetLabelSize(0.25);
    pull_frame->GetXaxis()->SetTitleSize(0.35);
    pull_frame->GetXaxis()->SetTitleOffset(0.755);
    pull_frame->GetXaxis()->SetNdivisions(505);
    pull_frame->GetYaxis()->SetLabelSize(0.095);
    pull_frame->GetYaxis()->SetRangeUser(-5, 5);
    pull_frame->GetYaxis()->SetNdivisions(5);
    pull_frame->GetYaxis()->SetTitle("Pull [#sigma]");
    pull_frame->GetYaxis()->SetTitleFont(42);
    pull_frame->GetYaxis()->SetTitleOffset(0.1);
    pull_frame->GetYaxis()->SetTitleSize(0.18);
    pull_frame->GetYaxis()->SetNdivisions(505);

    int observable_start = std::stoi(observable_strings[5]);
    int observable_stop = std::stoi(observable_strings[6]);

    if (generic_inputs._mc_or_rd)
    {
        observable_start = 5205;
        observable_stop = 5345;
    }

    // Horizontal zero line
    TLine* tline = new TLine(observable_start, 0, observable_stop, 0);

    // Drawing pulls
    pull_frame->Draw();
    tline->Draw("same");
    canvas->Update();
}

double plot_on_canvas(
    fit_objects fitted_objects,
    int ymax,
    input_data generic_inputs,
    TCanvas* canvas,
    int no_split_or_positive_negative
)
{
    // Combining all plotting functions to build canvas(es) containing the
    // data and the fit model. If canvas_selection == 0, only one set of pads
    // is to be drawn. Else, two sets of pads will be generated
    // (for comparison)

    canvas->cd();

    // Generate RooPlot frame with observable data
    RooPlot* main_frame = generate_frame(fitted_objects, generic_inputs);

    // Draw model over RooDataHist data on frame
    plot_on_frame(fitted_objects, generic_inputs, main_frame);

    // Print chi^2 of frame
    std::cout << "chi^2 = " << main_frame->chiSquare() << "\n";

    // Draw observable distribution on first canvas pad
    draw_first_pad(generic_inputs, ymax, canvas, main_frame, no_split_or_positive_negative);

    // Draw plot of residuals on second canvas pad
    draw_second_pad(fitted_objects, generic_inputs, main_frame, canvas, no_split_or_positive_negative);
    canvas->SetBottomMargin(0.3);
    canvas->Update();

    return main_frame->chiSquare();
}
