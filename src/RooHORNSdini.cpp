
#include "RooHORNSdini.h"

#include "RooAbsReal.h"
#include "RooFit.h"
#include "RooRealVar.h"
#include "TMath.h"

#include <iostream>
#include <math.h>

RooHORNSdini::RooHORNSdini(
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

RooHORNSdini::RooHORNSdini(const RooHORNSdini& other, const char* name)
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

double horns(const double& x, const double& a, const double& b, const double& csi, const double& sigma)
{
    double B_NEW = (a + b) / 2;
    double firstG1 = ((2 * (a - 2 * B_NEW + x) * sigma) / exp((a - x) * (a - x) / (2 * sigma * sigma))
                      - (2 * (b - 2 * B_NEW + x) * sigma) / exp(((b - x)) * (b - x) / (2 * sigma * sigma))
                      + sqrt(2 * M_PI) * ((B_NEW - x) * (B_NEW - x) + sigma * sigma)
                            * TMath::Erf((-a + x) / (sqrt(2) * sigma))
                      - sqrt(2 * M_PI) * ((B_NEW - x) * (B_NEW - x) + sigma * sigma)
                            * TMath::Erf((-b + x) / (sqrt(2) * sigma)))
                     / (2 * sqrt(2 * M_PI));
    double secondG1 =
        (((2 * sigma * (a * a + B_NEW * B_NEW + a * x + x * x - 2 * B_NEW * (a + x) + 2 * (sigma * sigma)))
              / exp((a - x) * (a - x) / (2 * (sigma * sigma)))
          - (2 * sigma * (b * b + B_NEW * B_NEW + b * x + x * x - 2 * B_NEW * (b + x) + 2 * (sigma * sigma)))
                / exp((b - x) * (b - x) / (2 * (sigma * sigma)))
          - sqrt(2 * M_PI) * (-((B_NEW - x) * (B_NEW - x) * x) + (2 * B_NEW - 3 * x) * (sigma * sigma))
                * TMath::Erf((-a + x) / (sqrt(2) * sigma))
          + sqrt(2 * M_PI) * (-((B_NEW - x) * (B_NEW - x) * x) + (2 * B_NEW - 3 * x) * (sigma * sigma))
                * TMath::Erf((-b + x) / (sqrt(2) * sigma)))
         / (2 * sqrt(2 * M_PI)));
    return fabs((1 - csi) * secondG1 + (b * csi - a) * firstG1);
}

Double_t RooHORNSdini::evaluate() const
{
    double v1 = horns((m - shift) * 0.001, a * 0.001, b * 0.001, csi, sigma * 0.001);
    double v2 = horns((m - shift) * 0.001, a * 0.001, b * 0.001, csi, sigma * ratio_sigma * 0.001);
    double v = (fraction_sigma * v1 + (1 - fraction_sigma) * v2);
    return v;
}
