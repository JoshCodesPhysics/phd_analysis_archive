#ifndef AMPGEN_FUNCTIONAL_H
#define AMPGEN_FUNCTIONAL_H 1
#include "AmpGen/ArgumentPack.h"
#include "AmpGen/EventList.h"
#include "AmpGen/MetaUtils.h"
#include "AmpGen/MinuitParameter.h"
#include "AmpGen/MinuitParameterSet.h"
#include "AmpGen/MsgService.h"
#include "AmpGen/NumericalIntegration.h"

#include <functional>
// #include <omp.h>
#include <TH1D.h>

namespace AmpGen
{

    struct proxy;

    template <class T>
    struct pdf_base
    {
        template <typename... Args>
        auto operator()(const Args&... args) const
        {
            return static_cast<const T*>(this)->operator()(args...);
        }

        void prepare()
        {
            return static_cast<T*>(this)->prepare();
        }

        double integral() const
        {
            return static_cast<T*>(this)->integral();
        }

        operator double() const
        {
            return double(*static_cast<const T*>(this));
        }
    };

    struct constant : public pdf_base<constant>
    {
        double value;

        template <class T>
        constant(const T& value)
            : value(value)
        {
        }

        template <typename... Args>
        auto operator()(const Args&... args) const
        {
            return value;
        }

        operator double() const
        {
            return value;
        }

        void prepare() {};

        double integral() const
        {
            return value;
        }
    };

    struct lambda : public pdf_base<lambda>
    {
        std::function<double(void)> fcn = {nullptr};
        double value = {0};

        operator double() const
        {
            return value;
        }

        template <typename T>
        lambda(const T& t)
            : fcn(t)
            , value(fcn())
        {
        }

        lambda()
            : fcn(nullptr)
        {
        }

        void prepare()
        {
            if (fcn == nullptr)
            {
                ERROR("FCN is nullptr");
            }
            value = fcn();
        }

        double integral() const
        {
            return value;
        }

        template <typename... Args>
        auto operator()(const Args&... args) const
        {
            return value;
        }
    };

    struct proxy : public pdf_base<proxy>
    {
        uint64_t m_magic{0x6f7270636967616d};  /// magic key word for unpacking lambda functions
        double m_value{0};
        MinuitParameter* m_parameter{nullptr};
        bool debug = false;

        proxy(MinuitParameter* parameter = nullptr)
            : m_parameter(parameter)
        {
        }

        template <typename... Args>
        auto operator()(const Args&... args) const
        {
            return m_value;
        }

        void prepare()
        {
            m_value = m_parameter->mean();
        }

        double getVal() const
        {
            return m_parameter->mean();
        }

        operator double() const
        {
            if (debug)
            {
                INFO(m_parameter << " " << m_value << " " << m_magic);
            }
            return m_parameter->mean();
        }

        MinuitParameter* operator->()
        {
            return m_parameter;
        }

        const MinuitParameter* operator->() const
        {
            return m_parameter;
        }

        double integral() const
        {
            return m_parameter->mean();
        }
    };

    template <class T1, class T2>
    struct pdf_sum : public pdf_base<pdf_sum<T1, T2>>
    {
        T1 m_t1;
        T2 m_t2;

        pdf_sum(const T1& t1, const T2& t2)
            : m_t1(t1)
            , m_t2(t2)
        {
        }

        template <typename... Args>
        auto operator()(const Args&... args) const
        {
            return m_t1(args...) + m_t2(args...);
        }

        void prepare()
        {
            m_t1.prepare();
            m_t2.prepare();
        }

        double integral() const
        {
            return m_t1.integral() + m_t2.integral();
        }

        operator double() const
        {
            return double(m_t1) + double(m_t2);
        }
    };

    template <class T1, class T2>
    struct pdf_sub : public pdf_base<pdf_sub<T1, T2>>
    {
        T1 m_t1;
        T2 m_t2;

        pdf_sub(const T1& t1, const T2& t2)
            : m_t1(t1)
            , m_t2(t2)
        {
        }

        template <typename... Args>
        auto operator()(const Args&... args) const
        {
            return m_t1(args...) - m_t2(args...);
        }

        void prepare()
        {
            m_t1.prepare();
            m_t2.prepare();
        }

        double integral() const
        {
            return m_t1.integral() - m_t2.integral();
        }

        operator double() const
        {
            return double(m_t1) - double(m_t2);
        }
    };

    template <class T1, class T2>
    struct pdf_prod : public pdf_base<pdf_prod<T1, T2>>
    {
        T1 m_t1;
        T2 m_t2;

        pdf_prod(const T1& t1, const T2& t2)
            : m_t1(t1)
            , m_t2(t2)
        {
        }

        template <typename... Args>
        auto operator()(const Args&... args) const
        {
            return m_t1(args...) * m_t2(args...);
        }

        void prepare()
        {
            m_t1.prepare();
            m_t2.prepare();
        }

        double integral() const
        {
            return m_t1.integral() * m_t2.integral();
        }

        operator double() const
        {
            return double(m_t1) * double(m_t2);
        }
    };

    template <class T, size_t dim = 1>
    struct pdf : public pdf_base<pdf<T, dim>>
    {
        T m_fcn;
        double m_norm;
        std::array<double, dim> m_min;
        std::array<double, dim> m_max;
        std::vector<proxy*> m_proxies;
        std::vector<double> m_last_values;

        pdf(const T& f, const std::array<double, dim>& min, const std::array<double, dim>& max)
            : m_fcn{f}
            , m_norm{1}
            , m_min{min}
            , m_max{max}
        {
            get_proxies();
        }

        pdf(const T& f, const double& min, const double& max)
            : m_fcn{f}
            , m_norm{1}
            , m_min{min}
            , m_max{max}
        {
            get_proxies();
        }

        template <typename... Args>
        auto operator()(const Args&... args) const
        {
            return m_fcn(args...) / m_norm;
        }

        void prepare()
        {
            // bool changed = false;
            for (unsigned int i = 0; i != m_proxies.size(); ++i)
            {
                auto& proxy = m_proxies[i];
                proxy->prepare();
                // if( proxy->m_value != m_last_values[i] ) changed = true;
                // m_last_values[i] = proxy->m_value;
            }
            m_norm = integrate_1d(m_fcn, m_min[0], m_max[0]);  // changed ? integrate_1d(m_fcn, m_min[0],
                                                               // m_max[0]) : m_norm;
            // INFO("nParameters = " << nParams() << "; " << m_norm << " " << m_min[0] << " " << m_max[0]);
            if (std::isnan(m_norm))
            {
                ERROR("range = [ " << m_min[0] << ", " << m_max[0] << "] = " << m_norm);
                for (auto& proxy : m_proxies)
                {
                    ERROR((*proxy)->name() << " = " << (*proxy)->mean());
                }
            }
        }

        void get_proxies()
        {
            char* begin = reinterpret_cast<char*>(&m_fcn);
            for (unsigned i = 0; i < sizeof(T); ++i)
            {
                uint64_t header = *(reinterpret_cast<uint64_t*>(begin + i));
                if (header == 0x6f7270636967616d)
                {
                    m_proxies.push_back(reinterpret_cast<proxy*>(begin + i));
                }
            }
            m_last_values.resize(m_proxies.size());
        }

        double integral() const
        {
            return 1;
        }
    };

    template <typename T>
    struct pdf_ref : public pdf_base<pdf_ref<T>>
    {
        T& pdf;
        pdf_ref(T& f)
            : pdf(f) {};

        void prepare()
        {
            pdf.prepare();
        }

        double integral()
        {
            return pdf.integral();
        }

        template <typename... Args>
        auto operator()(const Args&... args) const
        {
            return pdf(args...);
        }
    };

    template <unsigned dim = 1, typename T, typename... Args>
    pdf<T, dim> make_pdf(T&& f, const Args&... args)
    {
        return pdf<T, dim>(f, args...);
    }

    template <typename T1, typename T2>
    auto operator+(const pdf_base<T1>& t1, const pdf_base<T2>& t2)
    {
        return pdf_sum<T1, T2>(*static_cast<const T1*>(&t1), *static_cast<const T2*>(&t2));
    }

    template <typename T1, typename T2>
    auto operator-(const pdf_base<T1>& t1, const pdf_base<T2>& t2)
    {
        return pdf_sub<T1, T2>(*static_cast<const T1*>(&t1), *static_cast<const T2*>(&t2));
    }

    template <class T1, class T2>
    auto operator*(const pdf_base<T1>& t1, const pdf_base<T2>& t2)
    {
        return pdf_prod<T1, T2>(*static_cast<const T1*>(&t1), *static_cast<const T2*>(&t2));
    }

    template <class T>
    std::ostream& operator<<(std::ostream& os, const pdf_base<T>& it)
    {
        std::cout << "Supposely, cout'ing : " << type_string(it) << std::endl;
        return os << *static_cast<const T*>(&it);
    }

    template <class T>
    std::ostream& operator<<(std::ostream& os, const pdf<T>& it)
    {
        os << AmpGen::type_string(it) << "\n[";
        for (auto& proxy : it.m_proxies)
        {
            os << "{" << (*proxy)->name() << " = " << (*proxy)->mean() << "}\n";
        }
        os << "], norm = " << it.m_norm << "\n";
        return os;
    }

    static std::ostream& operator<<(std::ostream& os, const proxy& it)
    {
        return os << it.m_parameter->name() << " = " << it.m_parameter->mean();
    }

    static std::ostream& operator<<(std::ostream& os, const lambda& it)
    {
        return os << "λ() = " << it.fcn();
    }

    static std::ostream& operator<<(std::ostream& os, const constant& it)
    {
        return os << it.value << " (constant)";
    }

    template <class t1, class t2>
    std::ostream& operator<<(std::ostream& os, const pdf_sum<t1, t2>& it)
    {
        return os << "(" << it.m_t1 << " + " << it.m_t2 << ")";
    }

    template <class t1, class t2>
    std::ostream& operator<<(std::ostream& os, const pdf_prod<t1, t2>& it)
    {
        return os << "(" << it.m_t1 << " * " << it.m_t2 << ")";
    }

    static auto make_parameter(
        const std::string& name,
        const double& s,
        const double& f,
        MinuitParameterSet& mps,
        const double& min = 0,
        const double& max = 0,
        const Flag& flag = Flag::Free
    )
    {
        auto it = mps.addOrGet(name, flag, s, f, min, max);
        return proxy(it);
    }

    DECLARE_ARGUMENT(FillColor, int);
    DECLARE_ARGUMENT(FillAlpha, double);

    template <typename T, typename... Args>
    TH1D* make_plot(T fcn, const size_t& nBins, const double& min, const double& max, const Args&... args)
    {
        TH1D* h = new TH1D(("h_" + type_string<T>()).c_str(), "", nBins, min, max);
        auto argPack = ArgumentPack(args...);
        auto fill_color = argPack.getArg<AmpGen::FillColor>(-1).val;
        auto fill_alpha = argPack.getArg<AmpGen::FillAlpha>(-1).val;
        auto line_color = argPack.getArg<AmpGen::PlotOptions::LineColor>(kBlack).val;
        h->SetLineColor(line_color);
        h->SetLineWidth(2);
        h->SetMarkerSize(0);
        if (fill_color != -1)
        {
            h->SetFillColor(fill_color);
        }
        if (fill_alpha != -1)
        {
            h->SetFillColorAlpha(fill_color == -1 ? line_color : fill_color, fill_alpha);
        }
        fcn.prepare();
        for (unsigned i = 1; i <= nBins; ++i)
        {
            h->SetBinContent(
                i,
                h->GetXaxis()->GetBinCenter(i),
                integrate_1d(fcn, h->GetXaxis()->GetBinLowEdge(i), h->GetXaxis()->GetBinUpEdge(i))
            );
        }
        return h;
    }

    template <typename T>
    TH1D* make_hist(
        const std::vector<T>& container,
        const size_t& nBins,
        const double& min,
        const double& max,
        const std::string& name = "h_" + type_string<T>(),
        const int& lc = kBlack
    )
    {
        TH1D* h = new TH1D(name.c_str(), "", nBins, min, max);
        h->SetLineColor(lc);
        h->SetMarkerSize(0);
        for (auto& data : container)
        {
            h->Fill(data);
        }
        return h;
    }

    template <unsigned N, typename T>
    TH1D* make_hist(
        const std::vector<T>& container,
        const size_t& nBins,
        const double& min,
        const double& max,
        const std::string& name = "h_" + type_string<T>(),
        const int& lc = kBlack
    )
    {
        TH1D* h = new TH1D(name.c_str(), "", nBins, min, max);
        h->SetLineColor(lc);
        h->SetMarkerSize(0);
        for (const auto& data : container)
        {
            h->Fill(std::get<N>(data));
        }
        return h;
    }

    template <unsigned N, typename fcn_type, typename T>
    TH1D* make_weighted_hist(
        const std::vector<T>& container,
        const size_t& nBins,
        const double& min,
        const double& max,
        const fcn_type& weight_function,
        const std::string& name = "h_" + type_string<T>(),
        const int& lc = kBlack
    )
    {
        TH1D* h = new TH1D(name.c_str(), "", nBins, min, max);
        h->SetLineColor(lc);
        h->SetMarkerSize(0);
        for (const auto& data : container)
        {
            h->Fill(std::get<N>(data), weight_function(data));
        }
        return h;
    }
}
#endif
