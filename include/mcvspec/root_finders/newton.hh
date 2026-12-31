#pragma once

#include <cmath>

#include "spdlog/spdlog.h"

#include "root_finding.hh"

namespace mcvspec{ namespace root_finding{
namespace newton {

template<ScalarFunction F, ScalarFunction D>
class Newton {
public:
    using Func = F;
    using Deriv = D;
private:
    Func& func;
    Deriv& deriv;
    const Options options;
    double x,dx,f,df; // dx is delta to next estimate
public:
    Newton(Func& f, Deriv& df_dx, const Options& opts)
        : func(f), deriv(df_dx), options(opts)
    {}
    Newton(Func& f, Deriv& df_dx, double x0, const Options& opts)
        : func(f), deriv(df_dx), options(opts)
    {
        reset(x0);
    }
    Newton(Func& f, Deriv& df_dx, double x0, double f0, const Options& opts)
        : func(f), deriv(df_dx), options(opts)
    {
        reset(x0, f0);
    }
    Newton(Func& f, Deriv& df_dx, double x0, double f0, double df0, const Options& opts)
        : func(f), deriv(df_dx), options(opts)
    {
        reset(x0, f0, df0);
    }

    double coordinate() const noexcept { return x; }
    double value() const noexcept { return f; }
    double derivative() const noexcept { return df; }

    void reset(double x0, double f0, double df0){
        x = x0;
        dx = f/df;
        f = f0;
        df = df0;
    }
    Status reset(double x0, double f0){
        const Result df0 = deriv(x0);
        if(!df0.success()){
            spdlog::error("Newton::reset: df_dx({}) failed with status: {}", x0, df0.status);
            return Status::failure;
        }
        reset(x0, f0, df0);
        return Status::success;
    }
    Status reset(double x0){
        const Result f0 = func(x0);
        if(!f0.success()){
            spdlog::error("Newton::reset: f({}) failed with status: {}", x0, f0.status);
            return Status::failure;
        }
        return reset(x0, f0);
    }
    Status iterate();
    Result<double, Status> find_root();
};

template<ScalarFunction F, ScalarFunction D>
Status Newton<F,D>::iterate(){
    if(f==0){
        dx=0;
        spdlog::warn("Newton::iterate: exact root found at x = {}", x);
        return Status::success;
    }
    if(df==0){
        spdlog::error("Newton::iterate: zero derivative found at x = {}", x);
        return Status::zero_derivative;
    }

    const double x_eval = x-dx;

    const Result f_eval = func(x_eval);
    if(!f_eval.success()){
        spdlog::error("Newton::iterate: f({}) failed with status: {}", x_eval, f_eval.status);
        return Status::failure;
    }
    const Result df_eval = deriv(x_eval);
    if(!df_eval.success()){
        spdlog::error("Newton::iterate: df_dx({}) failed with status: {}", x_eval, df_eval.status);
        return Status::failure;
    }
    x = x_eval;
    dx = f/df;
    f = f_eval;
    df = df_eval;
    return Status::success;
}

template<ScalarFunction F, ScalarFunction D>
Result<double, Status> Newton<F,D>::find_root(){
    // this method actually returns one itteration beyond the state of the root
    // finder. This is becuase the hard part is computing f(x) and df/dx which
    // happens for each stage. The consequence of this is that, when the root
    // is returned there is no corresponding value of the function.
    for(unsigned int iter=0; iter<options.max_iter; ++iter){
        const Status status = iterate();
        if(status != Status::success){
            spdlog::error("Newton::find_root: failed with status ", status);
            return {.status=status};
        }
        if(std::abs(dx) < options.tol){
            spdlog::info("Newton::find_root: Root found at x={} f({})={}",x-dx,x,f);
            return {.payload=x-dx, .status=Status::success};
        }
    }
    spdlog::error("Newton::find_root: reached max_iter before convergence");
    return {.status=Status::max_iter_reached};
}

}}}
