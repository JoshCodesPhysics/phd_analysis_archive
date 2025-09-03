
/*-----------------------------------------------------------------------------------
Author: Paolo Gandini
Email:  paolo.gandini@cern.ch

Hill distribution convoluted with a Gaussian resolution function

-- v3 --
SHIFT included
EFFICIENCY CORRECTION included

-- v8 --
EFFICIENCY is a double GAUSSIAN: two extra parameters: ratio_sigma, fraction_sigma
-----------------------------------------------------------------------------------*/


#ifndef ROO_ROOHILLDINI
#define ROO_ROOHILLDINI

#include "input_data.h"
#include "RooAbsPdf.h"
#include "RooAbsReal.h"
#include "RooFit.h"
#include "RooHist.h"
#include "RooRealProxy.h"
#include "RooRealVar.h"
#include "Rtypes.h"
#include "TMath.h"
#include "TROOT.h"

#include <iostream>
#include <math.h>

class RooRealVar;

double hill(const double& m, const double& a, const double& b, const double& csi, const double& sigma);

class RooHILLdini : public RooAbsPdf
{
public:

    RooHILLdini(
        const std::string& name,
        RooAbsReal& _m,
        RooAbsReal& _a,
        RooAbsReal& _b,
        RooAbsReal& _csi,
        RooAbsReal& _shift,
        RooAbsReal& _sigma,
        RooAbsReal& _ratio_sigma,
        RooAbsReal& _fraction_sigma
    );
    RooHILLdini(const RooHILLdini& other, const char* name = 0);

    virtual TObject* clone(const char* newname) const
    {
        return new RooHILLdini(*this, newname);
    }

    virtual ~RooHILLdini() = default;

protected:

    RooRealProxy m;
    RooRealProxy a;
    RooRealProxy b;
    RooRealProxy csi;
    RooRealProxy shift;
    RooRealProxy sigma;
    RooRealProxy ratio_sigma;
    RooRealProxy fraction_sigma;
    Double_t evaluate() const;
};

void fit_hilldini_toy(input_data generic_inputs);

#endif
