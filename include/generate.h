#pragma once

#include "TRandom3.h"

template <typename T>
auto make_generator(const T& fcn, const double& min, const double& max, TRandom3* init)
{
    int initial_size = 1000000;
    double norm = 0;
    for (int i = 0; i != initial_size; ++i)
    {
        double x = init->Uniform(min, max);
        if (fcn(x) > norm)
        {
            norm = fcn(x);
        }
    }
    return [norm, fcn, min, max](TRandom3* rndm)
    {
        double x = 0;
        do
        {
            x = rndm->Uniform(min, max);
        } while (fcn(x) < norm * rndm->Rndm());
        return x;
    };
}
