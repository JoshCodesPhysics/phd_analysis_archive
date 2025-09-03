#include "ShapeProvider.h"

#include "ExtendedCruijff.h"
#include "RooHILLdini.h"
#include "RooHORNSdini.h"
#include "RooRealVar.h"

namespace
{
    RooAbsPdf* make_part_reco_pdf(
        RooRealVar& x,
        const std::string& component_name,
        const std::string& pdf_name,
        const std::vector<double>& params,
        std::string unique_name_addon
    )
    {
        auto a = new RooRealVar(
            (component_name + "_a" + unique_name_addon).c_str(),
            "",
            params[0],
            params[0] - 5,
            params[0] + 5
        );
        auto b = new RooRealVar(
            (component_name + "_b" + unique_name_addon).c_str(),
            "",
            params[1],
            params[1] - 5,
            params[1] + 5
        );
        auto csi = new RooRealVar((component_name + "_csi" + unique_name_addon).c_str(), "", params[2], 0.5, 1.5);
        auto shift = new RooRealVar((component_name + "_shift" + unique_name_addon).c_str(), "", params[3], 0.0, 0.0);
        auto r = new RooRealVar((component_name + "_r" + unique_name_addon).c_str(), "", params[4], 1.01, 5);
        auto f = new RooRealVar((component_name + "_f" + unique_name_addon).c_str(), "", params[5], 0.0, 1.0);
        auto sigma_p = new RooRealVar((component_name + "_sigma" + unique_name_addon).c_str(), "", params[6], 5, 15);
        a->setConstant(true);
        b->setConstant(true);
        csi->setConstant(true);
        shift->setConstant(true);
        r->setConstant(true);
        f->setConstant(true);
        sigma_p->setConstant(true);
        RooAbsPdf* pdf = nullptr;
        if (pdf_name == "RooHILLdini")
        {
            return new RooHILLdini(
                (component_name + unique_name_addon).c_str(),
                x,
                *a,
                *b,
                *csi,
                *shift,
                *sigma_p,
                *r,
                *f
            );
        }
        if (pdf_name == "RooHORNSdini")
        {
            return new RooHORNSdini(
                (component_name + unique_name_addon).c_str(),
                x,
                *a,
                *b,
                *csi,
                *shift,
                *sigma_p,
                *r,
                *f
            );
        }
        return pdf;
    }
}

RooAbsPdf* getShape(
    const std::string& name,
    RooRealVar& x,
    std::vector<double> cruijff_mean_sigmar_limits,
    std::string unique_name_addon,
    double hilldini_sigma_p,
    RooAbsReal* b0_mean
)
{
    std::map<std::string, std::vector<double>> params;
    params["B(s)0{D(s)*+{D(s)+,pi0},D-}"] = {5134.96, 5219.19, 0.992403, 0, 1.64661, 0.0414364, 5.4605};
    params["B(s)0{D(s)*+{gamma0,D(s)+},D-}"] = {5056.76, 5301.38, 0.892345, 0, 4.99999, 0.98755, 9.2562};
    params["B(s)0{D*(2010)-{D-,pi0},D(s)+}"] = {5141.12, 5212.1, 1.00219, 0, 3.79376, 0.966249, 8.72236};
    params["B(s)0{D*(2010)-{gamma0,D-},D(s)+}"] = {5056.46, 5300.31, 0.950911, 0, 2.43115, 3.49052e-05, 6.78956};
    params["B(s)0{D(s)+,D-}"] = {7.04586, 1, 0.149361, 0.12104, 0.323474, 1.25825, 134.834, 5366.88};
    params["B0{D(s)*+{gamma0,D(s)+},D-}"] = {4979.26, 5213.92, 0.946189, 0, 3.90582, 0.977936, hilldini_sigma_p};
    // sigma_p = 8.84317
    params["B0{D(s)+,D-}"] = {7.04586, 1, 0.149361, 0.12104, 0.323474, 1.25825, 134.834, 5280.17};

    if (name == "B0{D(s)+,D-}" || name == "B(s)0{D(s)+,D-}")
    {
        double mean_min, mean_max;
        std::string prefix;
        if (name == "B0{D(s)+,D-}")
        {
            mean_min = cruijff_mean_sigmar_limits[0];
            mean_max = cruijff_mean_sigmar_limits[1];
            prefix = "b0_";
        }
        else
        {
            mean_min = cruijff_mean_sigmar_limits[2];
            mean_max = cruijff_mean_sigmar_limits[3];
            prefix = "bs_";
        }

        auto p = params[name];
        RooRealVar* sigmaR = new RooRealVar(
            (prefix + "sigmaR" + unique_name_addon).c_str(),
            "",
            p[0],
            cruijff_mean_sigmar_limits[4],
            cruijff_mean_sigmar_limits[5]
        );
        RooRealVar* sigmaLR = new RooRealVar((prefix + "sigmaLR" + unique_name_addon).c_str(), "", p[1], 0.3, 3.0);
        RooRealVar* alphaL = new RooRealVar((prefix + "alphaL" + unique_name_addon).c_str(), "", p[2], 0, 1);
        RooRealVar* alphaR = new RooRealVar((prefix + "alphaR" + unique_name_addon).c_str(), "", p[3], 0, 1);
        RooRealVar* frac = new RooRealVar((prefix + "frac" + unique_name_addon).c_str(), "", p[4], 0.01, 1.0);
        RooRealVar* sigma2R = new RooRealVar((prefix + "sigma2R" + unique_name_addon).c_str(), "", p[5], 0.3, 2.0);
        RooRealVar* beta = new RooRealVar((prefix + "beta" + unique_name_addon).c_str(), "", p[6], 250., 250.);

        // sigmaR->setConstant(true);
        sigmaLR->setConstant(true);
        alphaL->setConstant(true);
        alphaR->setConstant(true);
        frac->setConstant(true);
        sigma2R->setConstant(true);
        beta->setConstant(true);

        RooAbsReal* mean;
        if (name == "B0{D(s)+,D-}")
        {
            mean = new RooRealVar((prefix + "mean" + unique_name_addon).c_str(), "", p[7], mean_min, mean_max);
        }
        else
        {
            alphaL->setConstant(true);
            double b0_bs_sep_value{87.36};
            double b0_bs_sep_error{0.12};
            RooRealVar* b0_bs_separation = new RooRealVar(
                ("b0_bs_separation" + unique_name_addon).c_str(),
                "PDG value of m(B0) and m(Bs) difference",
                b0_bs_sep_value
            );
            b0_bs_separation->setError(b0_bs_sep_error);

            mean = new RooFormulaVar(
                (prefix + "mean" + unique_name_addon).c_str(),
                "@0 + @1",
                RooArgList(*b0_mean, *b0_bs_separation)
            );
            // mean = new RooRealVar((prefix + "mean" + unique_name_addon).c_str(), "", p[7], mean_min,
            // mean_max);
        }

        return new ExtendedCruijff(
            (name + unique_name_addon).c_str(),
            "",
            x,
            *mean,
            *sigmaR,
            *sigmaLR,
            *alphaL,
            *alphaR,
            *beta,
            *sigma2R,
            *frac
        );
    }

    if (params.find(name) == params.end())
    {
        std::cout << "ERROR, " << name << " not found!" << std::endl;
        return nullptr;
    }
    return make_part_reco_pdf(
        x,
        name,
        name.find("gamma0") == std::string::npos ? "RooHORNSdini" : "RooHILLdini",
        params[name],
        unique_name_addon
    );
}
