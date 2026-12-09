#pragma once

#include <cmath>

#include "root_finding.hh"

namespace mcvspec{ namespace root_finding{
namespace newton {


template<ScalarFunction Func, ScalarFunction Deriv>
inline double find_root(Func& f, Deriv& df_dx, double x, const Options& opts){
    double dx;
    for(unsigned int iter=0; iter<opts.max_iter; ++iter){
        dx = f(x)/df_dx(x);
        x -= dx;
        if(std::abs(dx) > opts.tol){
            break;
        }
    }
    return x - f(x)/df_dx(x);
}

}}}
