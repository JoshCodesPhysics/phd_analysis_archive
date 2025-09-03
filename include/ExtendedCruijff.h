#ifndef EXTENDEDCRUIJFF
#define EXTENDEDCRUIJFF

#include "RooAbsPdf.h"
#include "RooAbsReal.h"
#include "RooFit.h"
#include "RooRealProxy.h"
#include "RooRealVar.h"

#include <iostream>
#include <math.h>


class RooRealVar;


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
);

class ExtendedCruijff : public RooAbsPdf
{
public:

    ExtendedCruijff(const char* name, const char* title, RooAbsReal&, RooAbsReal&, RooAbsReal&, RooAbsReal&, RooAbsReal&, RooAbsReal&, RooAbsReal&, RooAbsReal&, RooAbsReal&);
    ExtendedCruijff(const ExtendedCruijff& other, const char* name = 0);

    virtual TObject* clone(const char* newname) const
    {
        return new ExtendedCruijff(*this, newname);
    }

    inline virtual ~ExtendedCruijff()
    {
    }

protected:

    RooRealProxy m;
    RooRealProxy m0;
    RooRealProxy sigmaR;
    RooRealProxy sigmaLR;
    RooRealProxy alphaL;
    RooRealProxy alphaR;
    RooRealProxy beta;
    RooRealProxy sigma2R;
    RooRealProxy frac;

    double evaluate() const;
};

#endif
