#pragma once

#include "TMatrixD.h"

#include <functional>
#include <iostream>
#include <map>

struct splot
{
    splot() = default;

    splot(const unsigned nBins, double min, double max)
        : nBins(nBins)
        , min(min)
        , max(max)
    {
    }

    using pdf_type = std::function<double(double)>;
    using yield_type = double;

    template <typename T>
    struct HasPrepare
    {
        typedef char YesType[1];
        typedef char NoType[2];
        template <typename C>
        static YesType& test(decltype(&C::prepare));
        template <typename C>
        static NoType& test(...);

        enum
        {
            value = sizeof(test<T>(0)) == sizeof(YesType)
        };
    };

    template <typename other_pdf_type>
    void add(other_pdf_type opdf, const double& yield)
    {
        if constexpr (HasPrepare<other_pdf_type>::value)
        {
            opdf.prepare();
        }
        pdfs.emplace_back(opdf, yield);
    }

    double total(const double& x)
    {
        double t = 0;
        for (auto& [pdf, y] : pdfs)
        {
            t += y * pdf(x);
        }
        return t;
    }

    void calculate(const std::vector<std::pair<double, double>>& data)
    {
        results.resize(data.size() * pdfs.size());
        TMatrixD V(pdfs.size(), pdfs.size());
        for (auto [b, v] : data)
        {
            double denom = total(b);
            for (unsigned i = 0; i != pdfs.size(); ++i)
            {
                for (unsigned j = 0; j != pdfs.size(); ++j)
                {
                    V(i, j) += v * pdfs[i].first(b) * pdfs[j].first(b) / (denom * denom);
                }
            }
        }
        //    V.Print();

        V.Invert();
        std::vector<double> N(pdfs.size());
        double data_total = 0;
        for (unsigned i = 0; i != data.size(); ++i)
        {
            auto [b, w] = data[i];
            double t = total(b);
            data_total += w;
            for (unsigned m = 0; m != pdfs.size(); ++m)
            {
                for (unsigned n = 0; n != pdfs.size(); ++n)
                {
                    results[i * pdfs.size() + m] += V(m, n) * pdfs[n].first(b) / t;
                }
                N[m] += w * results[i * pdfs.size() + m];
            }
        }
        // double model_total{0};
        // for( unsigned int i = 0 ;i != pdfs.size(); ++i )
        // {
        //   std::cout << i << " n = " << N[i] << " " << pdfs[i].second << std::endl;
        //   model_total += N[i];
        // }
        // std::cout << "Total: " << data_total <<  "; Model = " << model_total << std::endl;
    }

    double operator()(const unsigned event, const unsigned cat) const
    {
        return results[event * pdfs.size() + cat];
    }

    double operator()(const double& x, const unsigned cat) const
    {
        unsigned bn = nBins * (x - min) / (max - min);
        return x >= max or x <= min ? 0 : operator()(bn, cat);
    }

    unsigned findBin(const double& x) const
    {
        return nBins * (x - min) / (max - min);
    }

    std::vector<double> results;
    std::vector<std::pair<pdf_type, yield_type>> pdfs;
    std::map<std::string, unsigned> keys;
    unsigned nBins;
    double min;
    double max;
};
