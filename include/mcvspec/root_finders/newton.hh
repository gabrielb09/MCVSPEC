#pragma once

#include <cmath>

#include "spdlog/spdlog.h"

#include "root_finding.hh"

namespace mcvspec{ namespace root_finding{
namespace newton {


template<ScalarFunction Func, ScalarFunction Deriv>
inline Result<double, Status> find_root(Func& f, Deriv& df_dx, double x, const Options& opts){
    using ResultType = Result<double, Status>;
    double dx;
    for(unsigned int iter=0; iter<opts.max_iter; ++iter){
        const Result f_eval = f(x);
        const Result df_eval = df_dx(x);
        if(!f_eval.success()||!df_eval.success()){
            return ResultType{.status=Status::failure};
        }
        dx = f_eval/df_eval;
        x -= dx;
        if(std::abs(dx) > opts.tol){
            break;
        }
    }
    const Result f_eval = f(x);
    const Result df_eval = df_dx(x);
    if(!f_eval.success()||!df_eval.success()){
        return ResultType{.status=Status::failure};
    }
    const double x_root = x - f_eval/df_eval;
    spdlog::info("newton::find_root: Root found at x={} f(x)<={}", x_root, f_eval);
    return ResultType{.payload = x - f_eval/df_eval, .result=Status::success};
}

}}}
