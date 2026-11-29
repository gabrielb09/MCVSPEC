#pragma once

#include <cmath>

#include "root_finding.hh"

namespace mcvspec{ namespace root_finding{
namespace newton {


template<ScalarFunction Func, ScalarFunction Deriv>
inline double find_root(Func& f, Deriv& df_dx, double x, const Options& opts){
    double dx;
    do{
        dx = f(x)/df_dx(x);
        x -= dx;
    }while(std::abs(dx) > opts.tol);
    return x - f(x)/df_dx(x);
}

}}}
