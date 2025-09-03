#include "PullPlots.h"

bool PullPlot::includeModelError = false;

TH1D* PullPlot::calculate_pull(TH1* data, TH1* model, bool includeModelError)
{
    TAxis* xaxis = data->GetXaxis();
    unsigned np = xaxis->GetNbins();
    double N = 0;  // xaxis->GetNbins();
    TH1D* pull = new TH1D("pull", "", np, xaxis->GetBinLowEdge(1), xaxis->GetBinLowEdge(1 + np));
    pull->GetXaxis()->SetNoExponent(true);
    double mean = 0;
    double sigma = 0;
    for (int i = 1; i <= xaxis->GetNbins(); ++i)
    {
        auto PDF = model->GetBinContent(i);
        auto val = data->GetBinContent(i);
        double f = (val - PDF)
                   / sqrt((includeModelError ? pow(model->GetBinError(i), 2) : 0) + pow(data->GetBinError(i), 2));
        // std::cout << "Bin: " << i << " val = " << val << " PDF = " << PDF << " " << model->GetBinError(i)
        // << " " << data->GetBinError(i) << std::endl;
        double sm = val == 0 ? 0 : f;
        pull->SetBinContent(i, sm);
        if (val != 0)
        {
            mean += f;
            sigma += f * f;
            N += 1;
        }
    }
    return pull;
}

PullPlot::PullPlot(TH1* data, std::vector<TH1D*> model, unsigned x, unsigned y, TH1D* pull, std::string canvas_name)
    : PullPlot(canvas_name.c_str(), x, y, 0.25)
{
    THStack* hs = new THStack();

    TH1D* total = (TH1D*) model[0]->Clone();
    hs->Add(model[0], "C HIST");
    for (size_t i = 1; i < model.size(); ++i)
    {
        total->Add(model[i]);
        hs->Add(model[i], "C HIST");
    }
    if (pull == nullptr)
    {
        pull = calculate_pull(data, total, includeModelError);
    }

    auto& pl = *this;
    pl.pull->cd();

    pull->SetFillStyle(1001);
    pull->SetFillColor(kBlack);
    pull->Draw("HIST");  // Draw the ratio plot

    pull->SetLineWidth(0);
    pull->GetYaxis()->SetRangeUser(-5.0, 5.0);
    pull->GetYaxis()->SetTitle("Pull");
    pull->GetYaxis()->SetTitleOffset(data->GetYaxis()->GetTitleOffset() / pl.sf2);
    pull->GetYaxis()->SetNdivisions(202);

    TLine* l1 = new TLine(
        pull->GetXaxis()->GetBinLowEdge(1),
        -3,
        pull->GetXaxis()->GetBinLowEdge(1 + pull->GetXaxis()->GetNbins()),
        -3
    );
    TLine* l2 = new TLine(
        pull->GetXaxis()->GetBinLowEdge(1),
        +3,
        pull->GetXaxis()->GetBinLowEdge(1 + pull->GetXaxis()->GetNbins()),
        +3
    );
    l1->SetLineStyle(kDashed);
    l2->SetLineStyle(kDashed);

    l1->SetLineColor(kGray);
    l1->Draw();
    l2->SetLineColor(kGray);
    l2->Draw();
    pull->GetXaxis()->SetTitle(data->GetXaxis()->GetTitle());
    data->GetXaxis()->SetTitle("");
    data->GetXaxis()->SetLabelSize(0);

    pull->GetYaxis()->SetLabelSize(pull->GetYaxis()->GetLabelSize() * pl.sf2);
    pull->GetXaxis()->SetLabelSize(pull->GetXaxis()->GetLabelSize() * pl.sf2);
    pull->GetYaxis()->SetTitleSize(pull->GetYaxis()->GetTitleSize() * pl.sf2);
    pull->GetXaxis()->SetTitleSize(pull->GetXaxis()->GetTitleSize() * pl.sf2);
    pull->GetXaxis()->SetTickLength(pull->GetXaxis()->GetTickLength() * pl.sf2);

    data->GetYaxis()->SetLabelSize(data->GetYaxis()->GetLabelSize() * pl.sf1);
    data->GetXaxis()->SetLabelSize(data->GetXaxis()->GetLabelSize() * pl.sf1);
    data->GetYaxis()->SetTitleSize(data->GetYaxis()->GetTitleSize() * pl.sf1);
    data->GetXaxis()->SetTitleSize(data->GetXaxis()->GetTitleSize() * pl.sf1);
    data->GetXaxis()->SetTickLength(data->GetXaxis()->GetTickLength() * pl.sf1);

    pull->SetStats(0);

    pl.top->cd();
    data->Draw("E1");
    hs->Draw("same");
    data->Draw("E1 same");
    pl.top->RedrawAxis();
    pl.pull->cd();
    pl.pull->RedrawAxis();
    pl.pull->Update();
    pl.cnv->cd();
}

PullPlot::PullPlot(const std::string& name, const double& x0, const double& y0, const double& f, const double& margin)
{
    double h = gStyle->GetPadTopMargin();
    double l = gStyle->GetPadBottomMargin();

    double w = y0;
    double y = w * (1 - h - l);
    double y2 = f * y;
    double h_abs = w * h;
    double l_abs = w * l;
    double w2 = y + y2 + h_abs + l_abs;
    double sf = w / w2;
    sf1 = sf * w2 / (h_abs + y);
    sf2 = sf * w2 / (l_abs + y2);

    cnv = new TCanvas(name.c_str(), "", x0, w2);
    pull = new TPad("pad2", "pad2", 0.0, 0.0, 1.0, (l_abs + y2) / w2);
    pull->SetTopMargin(margin / 2.);
    pull->SetBottomMargin(l_abs / (y2 + l_abs));
    pull->Draw();
    cnv->cd();

    top = new TPad("pad1", "pad1", 0.0, (l_abs + y2) / w2, 1.0, 1.0);
    top->SetBottomMargin(margin / 2.);
    top->SetTopMargin(h_abs / (y + h_abs));
    top->Draw();
    cnv->cd();
}
