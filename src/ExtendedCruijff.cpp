#include "ExtendedCruijff.h"

ExtendedCruijff::ExtendedCruijff(
    const char* name,
    const char* title,
    RooAbsReal& m,
    RooAbsReal& m0,
    RooAbsReal& sigmaR,
    RooAbsReal& sigmaLR,
    RooAbsReal& alphaL,
    RooAbsReal& alphaR,
    RooAbsReal& beta,
    RooAbsReal& sigma2R,
    RooAbsReal& frac
)
    : RooAbsPdf(name, title)
    , m("m", "", this, m)
    , m0("m0", "", this, m0)
    , sigmaR("sigmaR", "", this, sigmaR)
    , sigmaLR("sigmaLR", "", this, sigmaLR)
    , alphaL("alphaL", "", this, alphaL)
    , alphaR("alphaR", "", this, alphaR)
    , beta("beta", "", this, beta)
    , sigma2R("sigma2R", "", this, sigma2R)
    , frac("frac", "", this, frac)
{
}

ExtendedCruijff::ExtendedCruijff(const ExtendedCruijff& other, const char* name)
    : RooAbsPdf(other, name)
    , m("m", this, other.m)
    , m0("m0", this, other.m0)
    , sigmaR("sigmaR", this, other.sigmaR)
    , sigmaLR("sigmaLR", this, other.sigmaLR)
    , alphaL("alphaL", this, other.alphaL)
    , alphaR("alphaR", this, other.alphaR)
    , beta("beta", this, other.beta)
    , sigma2R("sigma2R", this, other.sigma2R)
    , frac("frac", this, other.frac)
{
}

double cruijffPlusGaussian(
    const double& m,
    const double& m0,
    const double& sigmaR,
    const double& sigmaLR,
    const double& alphaL,
    const double& alphaR,
    const double& beta,
    const double& sigma2R,
    const double& frac
)
{
    double dx = (m - m0);
    double sigma = sigmaR * (dx < 0 ? sigmaLR : 1);
    double alpha = dx < 0 ? alphaL : alphaR;
    double n1 = 4. / (sigmaR * (1 + sigmaLR));
    double n2 = 2. / (sigmaR * sigma2R);
    return (1 - frac) * n1
               * exp(-dx * dx * (1. + alpha * dx * dx / (2 * beta * beta)) / (2 * sigma * sigma + alpha * dx * dx))
           + frac * n2 * exp(-(dx * dx) / (2 * sigma2R * sigma2R * sigmaR * sigmaR));
}

Double_t ExtendedCruijff::evaluate() const
{
    return cruijffPlusGaussian(m, m0, sigmaR, sigmaLR, alphaL, alphaR, beta, sigma2R, frac);
}
