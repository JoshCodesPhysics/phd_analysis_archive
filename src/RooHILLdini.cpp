#include "RooHILLdini.h"

#include "generate_rooplot.h"
#include "ShapeProvider.h"
#include "signal_plot_toolkit.h"
#include "utils.h"

RooHILLdini::RooHILLdini(
    const std::string& name,
    RooAbsReal& _m,
    RooAbsReal& _a,
    RooAbsReal& _b,
    RooAbsReal& _csi,
    RooAbsReal& _shift,
    RooAbsReal& _sigma,
    RooAbsReal& _ratio_sigma,
    RooAbsReal& _fraction_sigma
)
    : RooAbsPdf(name.c_str(), "")
    , m("m", "Dependent", this, _m)
    , a("a", "a", this, _a)
    , b("b", "b", this, _b)
    , csi("csi", "csi", this, _csi)
    , shift("shift", "shift", this, _shift)
    , sigma("sigma", "sigma", this, _sigma)
    , ratio_sigma("ratio_sigma", "ratio_sigma", this, _ratio_sigma)
    , fraction_sigma("fraction_sigma", "fraction_sigma", this, _fraction_sigma)
{
}

RooHILLdini::RooHILLdini(const RooHILLdini& other, const char* name)
    : RooAbsPdf(other, name)
    , m("m", this, other.m)
    , a("a", this, other.a)
    , b("b", this, other.b)
    , csi("csi", this, other.csi)
    , shift("shift", this, other.shift)
    , sigma("sigma", this, other.sigma)
    , ratio_sigma("ratio_sigma", this, other.ratio_sigma)
    , fraction_sigma("fraction_sigma", this, other.fraction_sigma)
{
}

double hill(const double& m, const double& a, const double& b, const double& csi, const double& sigma)
{
    double firstG1 = (2 * exp(-(a - m) * (a - m) / (2 * sigma * sigma)) * sigma * (b - m)
                      + 2 * exp(-((b - m) * (b - m)) / (2 * sigma * sigma)) * sigma * (-a + m)
                      - sqrt(2 * M_PI) * (a * b + sigma * sigma - (a + b) * m + (m * m))
                            * TMath::Erf((-a + m) / (sqrt(2) * sigma))
                      + sqrt(2 * M_PI) * (a * b + sigma * sigma - (a + b) * m + (m * m))
                            * TMath::Erf((-b + m) / (sqrt(2) * sigma)))
                     / (2 * sqrt(2 * M_PI));
    return fabs((1 - csi) / (b - a) * (m) + (b * csi - a) / (b - a)) * fabs(firstG1);
}

Double_t RooHILLdini::evaluate() const
{
    return fabs(
        fraction_sigma * hill((m - shift) * 0.001, a * 0.001, b * 0.001, csi, sigma * 0.001)
        + (1 - fraction_sigma)
              * hill((m - shift) * 0.001, a * 0.001, b * 0.001, csi, sigma * ratio_sigma * 0.001)
    );
}

void plot_hilldini_toy(input_data generic_inputs, RooAddPdf* total, RooRealVar* observable, RooDataHist* toy)
{
    std::vector<std::string> observable_strings = generic_inputs.get_observable_strings();

    int number_of_bins = std::stoi(generic_inputs.get_observable_strings()[4]);

    TCanvas* canvas = new TCanvas("canvas", "canvas", 2560, 1440);
    canvas->cd();
    canvas->SetBottomMargin(0.5);
    std::string frame_title = "Hilldini Distribution";
    // Generating roofit frame
    RooPlot* main_frame = observable->frame(RooFit::Title(frame_title.c_str()));

    // Plotting histogram, pdf and optional gaussian components
    toy->plotOn(main_frame, RooFit::Name("Data"), RooFit::Binning(number_of_bins));

    // Without this line the plot just doesn't work
    observable->setBins(std::stoi(observable_strings[4]));
    int ymax{925};

    total->SetName("b0hilldini");
    total->plotOn(
        main_frame,
        RooFit::Name("B0Hilldini"),
        RooFit::Components("b0hilldini"),
        RooFit::LineColor(kBlue),
        RooFit::LineStyle(kDashed)
    );

    // gPad->SetLeftMargin(0.2);
    // gPad->SetBottomMargin(0.99);

    TPad* tpad0 = new TPad("tpad0", "tpad0", 0., 0., 1.0, 1.0);
    // Making e x t r a sure we get logy

    tpad0->SetLeftMargin(0.2);
    tpad0->Draw();
    tpad0->cd();
    canvas->Update();

    main_frame->GetXaxis()->SetLabelSize(0.1);
    main_frame->GetXaxis()->SetTitleSize(0.01);
    main_frame->GetYaxis()->SetTitleOffset(1.25);
    main_frame->GetYaxis()->SetTitle("Candidates");

    main_frame->SetMinimum(1);
    main_frame->SetMaximum(ymax);

    TText* txt = new TText(2, 100, "LHCb preliminary");
    txt->SetTextSize(0.03);
    txt->SetTextColor(kBlack);
    // main_frame->addObject(txt);

    main_frame->Draw();

    // Generating plot legend
    TLegend* leg = new TLegend(0.7, 0.75, 0.9, 0.9);

    leg->AddEntry(
        "B0Hilldini",
        "B^{0} \\rightarrow D_{s}^{*+}"
        "(\\gamma^{0} D_{s}^{+}) D^{-}",
        "l"
    );
    leg->SetTextSize(0.0275);

    leg->Draw("sames");
    canvas->Update();

    RooHist* residuals = main_frame->residHist();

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

    for (int i{0}; i < number_of_bins; i++)
    {
        pull_distances->GetPoint(i, x_coord, y_coord);
        pull_hist->Fill(y_coord);
    }

    // Generate second pad
    TPad* tpad1 = new TPad("tpad1", "tpad1", 0.0, 0.0, 1., 0.17);

    tpad1->SetTopMargin(0.001);
    tpad1->SetBottomMargin(0.5);
    tpad1->SetLeftMargin(0.2);
    tpad1->Draw();
    tpad1->cd();
    canvas->Update();

    // Dimensions of pull frame
    pull_frame->GetYaxis()->SetLabelSize(0.095);
    pull_frame->GetYaxis()->SetRangeUser(-5, 5);
    pull_frame->GetYaxis()->SetNdivisions(5);
    pull_frame->GetYaxis()->SetTitle("Pull [#sigma]");
    pull_frame->GetYaxis()->SetTitleFont(42);
    pull_frame->GetYaxis()->SetTitleOffset(0.2);
    pull_frame->GetYaxis()->SetTitleSize(0.2);
    pull_frame->GetXaxis()->SetLabelSize(0.15);
    pull_frame->GetXaxis()->SetTitleSize(0.2);
    pull_frame->GetXaxis()->SetTitleOffset(0.9);
    pull_frame->GetXaxis()->SetTitle("m(D_{s}^{*+}(\\gamma^{0}"
                                     " D_{s}^{+}) D^{-})");

    int observable_start = round(observable->getMin());
    int observable_stop = round(observable->getMax());

    // Horizontal zero line
    TLine* tline = new TLine(observable_start, 0, observable_stop, 0);

    // Drawing pulls
    pull_frame->Draw();
    tline->Draw("same");
    canvas->Update();

    std::string plot_full_path = generic_inputs.get_plot_directory() + "b0_hilldini_toy_fit";
    // canvas->Update();
    canvas->SaveAs((plot_full_path + ".tex").c_str());
    canvas->SaveAs((plot_full_path + ".C").c_str());
    canvas->SaveAs((plot_full_path + ".svg").c_str());
}

void fit_hilldini_toy(input_data generic_inputs)
{
    // Generate toy from fixed hilldini pdf and then float variables
    // and refit

    using namespace RooFit;

    RooRealVar* observable = generate_observable(generic_inputs);
    observable->setMin(4975);
    observable->setMax(5225);

    int number_of_bins = std::stoi(generic_inputs.get_observable_strings()[4]);
    observable->setBins(number_of_bins);

    double_vectors parameter_values = generic_inputs.get_parameter_values();

    std::vector<int> starting_yields(parameter_values[2].begin(), parameter_values[2].end());

    int back_yield_initial = 7.5e4;
    int back_yield_max = 1.5e5;

    RooAbsPdf* hilldini =
        // Cruijff mean, sigmar and unique string addon not needed
        getShape("B0{D(s)*+{gamma0,D(s)+},D-}", *observable, {}, "");

    RooRealVar* hilldini_yield = new RooRealVar(
        "b0_hilldini_yield",
        "Yield for B0 hilldini background",
        back_yield_initial,
        1,
        back_yield_max
    );

    auto hilldini_signal_parameters = utils::getVariables(hilldini);
    for (auto& [key, value] : hilldini_signal_parameters)
    {
        // std::cout << "Seeing if we should fix " << key << "\n";
        if (key.compare("B0{D(s)*+{gamma0,D(s)+},D-}_shift") != 0)
        {
            value->setConstant(false);
        }
    }

    RooAddPdf* total = new RooAddPdf(
        "background_model",
        "Full Hilldini Model",
        RooArgList(*hilldini),
        RooArgList(*hilldini_yield)
    );

    RooDataHist* toy = total->generate(RooArgSet(*observable))->binnedClone();

    RooAbsReal* nll = total->createNLL(*toy);
    RooMinimizer m(*nll);
    m.minimize("Minuit2", "Migrad");
    m.hesse();

    std::cout << "PDF print:\n";
    total->Print();
    std::cout << "\n";

    plot_hilldini_toy(generic_inputs, total, observable, toy);
}
