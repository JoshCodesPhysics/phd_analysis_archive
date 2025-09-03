#include "BinnedSPlot.h"

using namespace RooFit;

template <typename return_type>
std::vector<return_type*> make_container(const RooArgList& args)
{
    std::vector<return_type*> rt;
    for (int i = 0; i != args.getSize(); ++i)
    {
        auto t = dynamic_cast<return_type*>(args.at(i));
        if (t != nullptr)
        {
            rt.push_back(t);
        }
    }
    return rt;
}

std::function<double(double)> BinnedSPlot::detail::make_function(RooAbsPdf* pdf, RooRealVar* var, double yield)
{
    return [pdf, var, yield](double x)
    {
        var->setVal(x);
        auto args = RooArgSet(*var);
        return yield * pdf->getValV(&args);
    };
}

std::vector<std::pair<double, double>>
BinnedSPlot::detail::convert_histogram(RooDataHist& data, RooRealVar* var)
{
    std::vector<std::pair<double, double>> datas;
    for (int i = 0; i != data.numEntries(); ++i)
    {
        auto entry = *data.get(i);
        datas.emplace_back(dynamic_cast<RooRealVar&>(entry[var->GetName()]).getVal(), data.weight(entry));
    }
    return datas;
}

TH1D* BinnedSPlot::detail::make_hist(RooAbsPdf* pdf, RooRealVar* var, const double& norm)
{
    auto binning = &var->getBinning();

    TH1D* hdata = new TH1D(
        (std::string("h") + pdf->GetName()).c_str(),
        "",
        binning->numBins(),
        binning->lowBound(),
        binning->highBound()
    );
    auto f = BinnedSPlot::detail::make_function(pdf, var);

    for (unsigned bin = 0; bin != unsigned(hdata->GetXaxis()->GetNbins()); ++bin)
    {
        double l = hdata->GetXaxis()->GetBinLowEdge(bin + 1);
        double h = hdata->GetXaxis()->GetBinUpEdge(bin + 1);
        hdata->SetBinContent(bin + 1, BinnedSPlot::detail::integral_3p(f, l, h));
    }
    hdata->Scale(norm / hdata->Integral());
    hdata->SetMarkerSize(0);
    hdata->SetMarkerStyle(0);
    hdata->Sumw2();
    return hdata;
}

double BinnedSPlot::detail::integral_3p(std::function<double(double)>& f, const double& l, const double& h)
{
    double d = 0.5 * (h - l);
    double a = 0.5 * (h + l);
    double xsi = sqrt(3. / 5.);
    return d * ((8. / 9.) * f(a) + (5. / 9.) * (f(xsi * d + a) + f(-xsi * d + a)));
}

std::tuple<TCanvas*, TH1D*, std::vector<TH1D*>, TH1D*> BinnedSPlot::make_figure(
    RooDataHist& data,
    RooAbsPdf* pdf,
    RooRealVar* var,
    const unsigned rebin,
    const double& bMin,
    const double& bMax
)
{
    std::vector<TH1D*> plots;
    std::vector<std::function<double(double)>> functions;
    auto binning = &var->getBinning();
    std::vector<RooAbsPdf*> pdfs;
    std::vector<RooAbsReal*> yc;

    if (dynamic_cast<RooAddPdf*>(pdf) != nullptr)
    {
        auto as_sum = dynamic_cast<RooAddPdf*>(pdf);
        yc = make_container<RooAbsReal>(as_sum->coefList());
        pdfs = make_container<RooAbsPdf>(as_sum->pdfList());
    }
    else
    {
        pdfs.push_back(pdf);
        yc.push_back(nullptr);
    }

    double sf = 1.;  // /1000.;

    for (unsigned i = 0; i != pdfs.size(); ++i)
    {
        const auto& pdf = pdfs[i];
        functions.push_back(
            detail::make_function(pdf, var, yc[i] == nullptr ? data.sumEntries() : yc[i]->getVal())
        );
        plots.emplace_back(new TH1D(
            pdf->GetName(),
            pdf->GetTitle(),
            binning->numBins() / rebin,
            sf * binning->lowBound(),
            sf * binning->highBound()
        ));
    }
    double bl = (sf * binning->highBound() - sf * binning->lowBound()) * rebin / binning->numBins();
    TH1D* hdata = new TH1D(
        "data",
        (";" + std::string(var->GetTitle()) + "; \\text{Entries} / " + std::to_string(bl)
         + std::string(var->getUnit()))
            .c_str(),
        binning->numBins() / rebin,
        sf * binning->lowBound(),
        sf * binning->highBound()
    );
    auto datas = detail::convert_histogram(data, var);
    TH1D* residual = new TH1D(
        "residual",
        "",
        binning->numBins() / rebin,
        sf * binning->lowBound(),
        sf * binning->highBound()
    );
    for (int i = 0; i != data.numEntries(); i += rebin)
    {
        double wt = 0;
        bool blind = false;
        for (unsigned j = 0; j != rebin; ++j)
        {
            auto [m, w] = datas[i + j];
            blind |= bMin != -1 && bMax != -1 && m > bMin && m < bMax;
            wt += w;
        }
        if (!blind)
        {
            hdata->SetBinContent(i / rebin + 1, wt);
        }
        double total = 0;
        for (unsigned f = 0; f != pdfs.size(); ++f)
        {
            double wt = 0;
            double l = plots[f]->GetXaxis()->GetBinLowEdge(i / double(rebin) + 1) / sf;
            double h = plots[f]->GetXaxis()->GetBinUpEdge(i / double(rebin) + 1) / sf;
            double s = (h - l) / double(rebin);
            for (unsigned j = 0; j != rebin; ++j)
            {
                wt += detail::integral_3p(functions[f], l + s * j, l + s * (j + 1));
            }
            if (!blind)
            {
                plots[f]->SetBinContent(i / double(rebin) + 1, wt);
            }
            total += wt;
        }
        residual->SetBinContent(i / double(rebin) + 1, wt == 0 ? 0 : (wt - total) / sqrt(wt));
    }
    TCanvas* c1 = new TCanvas("c1", "", 500, 400);
    hdata->Draw("E");
    hdata->SetLineColor(kBlack);
    THStack* hs = new THStack();
    std::sort(
        plots.begin(),
        plots.end(),
        [](auto& p1, auto& p2)
        {
            return p1->Integral() < p2->Integral();
        }
    );
    for (const auto& plot : plots)
    {
        hs->Add(plot, "C HIST");
    }
    hs->Draw("same");
    hdata->Draw("E same");
    return std::make_tuple(c1, hdata, plots, residual);
}

splot BinnedSPlot::make_sweights(RooDataHist& data, RooAddPdf* pdf, RooRealVar* var, double min, double max)
{
    std::vector<TH1D*> plots, splots;
    auto binning = &var->getBinning();
    auto yc = make_container<RooAbsReal>(pdf->coefList());
    auto pdfs = make_container<RooAbsPdf>(pdf->pdfList());
    unsigned nBins = binning->numBins();
    unsigned bMin = 0;
    //  if( min != -1 )
    //  {
    //    double width = (binning->highBound() - binning->lowBound() ) /binning->numBins();
    //    nBins = (max-min)/width;
    //    bMin = (min - binning->lowBound() ) / width;
    //    min  = binning->lowBound() + bMin * width;
    //    std::cout << "Rounded min to: " << min << " corresponds to bin: "<< bMin << std::endl;
    //    max = binning->lowBound() + (bMin+nBins+1)*width;
    //  }
    //  else {
    min = binning->lowBound();
    max = binning->highBound();
    //  }
    splot sweights(nBins, min, max);
    for (unsigned int i = 0; i != yc.size(); ++i)
    {
        auto& pdf = pdfs[i];
        auto funct = detail::make_function(pdf, var);
        auto yield = yc[i]->getVal();
        // * AmpGen::integrate_1d(funct, min, max) / AmpGen::integrate_1d(funct, binning->lowBound(),
        // binning->highBound() );
        // double correction = AmpGen::integrate_1d(funct, min, max) / AmpGen::integrate_1d(funct,
        // binning->lowBound(), binning->highBound() );
        //    if( yield > 5 )
        //    {
        // std::cout << i << " = " << pdf->GetName() << yc[i]->getVal() << " * " << correction << " = " <<
        // yield  << std::endl;
        sweights.add(funct, yield);
        splots.emplace_back(
            new TH1D((std::string("weight_") + pdf->GetName()).c_str(), pdf->GetTitle(), nBins, min, max)
        );
        sweights.keys[pdf->GetName()] = sweights.pdfs.size() - 1;
        //    }
    }
    if (splots.size() == 0)
    {
        std::cout << ("No PDF with more than 1 event, something wrong, has gone ...") << std::endl;
    }
    std::vector<std::pair<double, double>> datas;
    for (unsigned i = bMin; i != bMin + nBins; ++i)
    {
        auto entry = *data.get(i);
        datas.emplace_back(dynamic_cast<RooRealVar&>(entry[var->GetName()]).getVal(), data.weight(entry));
    }
    sweights.calculate(datas);
    for (unsigned i = 0; i != datas.size(); ++i)
    {
        auto [m, w] = datas[i];
        for (unsigned f = 0; f != sweights.pdfs.size(); ++f)
        {
            splots[f]->SetBinContent(i + 1, sweights(m, f));
        }
    }
    for (auto& p : splots)
    {
        p->Write();
    }

    return sweights;
}

splot BinnedSPlot::make_sweights(RooDataHist& data, RooAddPdf* pdf, RooRealVar* var)
{
    std::vector<TH1D*> plots, splots;
    auto binning = &var->getBinning();
    auto yc = make_container<RooAbsReal>(pdf->coefList());
    auto pdfs = make_container<RooAbsPdf>(pdf->pdfList());
    unsigned nBins = binning->numBins();
    unsigned bMin = 0;
    auto min = binning->lowBound();
    auto max = binning->highBound();
    splot sweights(nBins, min, max);
    for (unsigned int i = 0; i != yc.size(); ++i)
    {
        auto& pdf = pdfs[i];
        sweights.add(detail::make_function(pdf, var), yc[i]->getVal());
        splots.emplace_back(
            new TH1D((std::string("weight_") + pdf->GetName()).c_str(), pdf->GetTitle(), nBins, min, max)
        );
        //  std::cout << i << " = " << pdf->GetName() << yc[i]->getVal() << std::endl;
        sweights.keys[pdf->GetName()] = sweights.pdfs.size() - 1;
    }
    if (splots.size() == 0)
    {
        std::cout << ("No PDF with more than 1 event, something wrong, has gone ...") << std::endl;
    }
    std::vector<std::pair<double, double>> datas;
    for (unsigned i = bMin; i != bMin + nBins; ++i)
    {
        auto entry = *data.get(i);
        datas.emplace_back(dynamic_cast<RooRealVar&>(entry[var->GetName()]).getVal(), data.weight(entry));
    }
    sweights.calculate(datas);
    for (unsigned i = 0; i != datas.size(); ++i)
    {
        auto [m, w] = datas[i];
        for (unsigned f = 0; f != sweights.pdfs.size(); ++f)
        {
            splots[f]->SetBinContent(i + 1, sweights(m, f));
        }
    }
    for (auto& p : splots)
    {
        p->Write();
    }
    return sweights;
}

/*
TH1D* BinnedSPlot::detail::generate( const std::string& name, const std::function<double(double)>& fcn, const
int& N, const int& nBins, const double& min, const double& max, TRandom3* rndm )
{
  auto dp = generate(fcn, N, min, max, rndm );
  TH1D* rt = new TH1D( name.c_str(), "", nBins, min, max );
  for( auto& p : dp ) rt->Fill( p );
  return rt;
}
*/
