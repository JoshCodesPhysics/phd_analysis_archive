#ifndef _UTILS
#define _UTILS

#include "RooRealVar.h"

#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace utils
{
    template <typename iterator_type, typename functor_type>
    std::string
    vectorToString(iterator_type begin, iterator_type end, const std::string& delim, functor_type fcn)
    {
        std::stringstream ss;
        if (begin == end)
        {
            return "";
        }
        for (auto it = begin; it != end - 1; ++it)
        {
            ss << fcn(*it) << delim;
        }
        ss << fcn(*(end - 1));
        return ss.str();
    }

    template <
        typename container_type,
        typename vtype = typename container_type::value_type,
        typename functor_type = std::function<vtype(const vtype&)>>
    std::string vectorToString(
        const container_type& obj,
        const std::string& delim = "",
        const functor_type& f =
            [](const auto& arg)
        {
            return arg;
        }
    )
    {
        return vectorToString(std::begin(obj), std::end(obj), delim, f);
    }

    template <class return_type = RooRealVar>
    std::map<std::string, return_type*> getVariables(RooAbsPdf* pdf)
    {
        auto params = pdf->getVariables();
        std::map<std::string, return_type*> vars;
        TIterator* iter = params->createIterator();
        TObject* obj = iter->Next();
        while (obj)
        {
            return_type* arg = dynamic_cast<return_type*>(obj);
            if (arg != nullptr)
            {
                vars[arg->GetName()] = arg;
            }
            obj = iter->Next();
        }
        return vars;
    }
}

#endif