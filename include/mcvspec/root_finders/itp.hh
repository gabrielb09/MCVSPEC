#pragma once

#include <cmath>

#include "spdlog/spdlog.h"

#include "root_finding.hh"
#include "status.hh"

namespace mcvspec{ namespace root_finding{
namespace itp {

// note, these are defined here for consistency with the ITP parameterization
// however, my implementation of the ITP method assumes these values and is
// simplified accordingly. As such, changing these values has no impact on the
// algorithm as written.

constexpr double k1 = 0.2; // actually 0.2/(b-a)
constexpr double k2 = 2;
constexpr double n0 = 1;

template<ScalarFunction F>
class ITP {
public:
    using Func = F;
private:
    Func& func;
    const Options options;
    Bounds bounds;
    Bounds fvals;
    double r0;
    double kappa;
public:
    ITP(Func& f, const Options& opts)
        : func(f), options(opts)
    {}
    ITP(Func& f, Bounds x0, const Options& opts)
        : func(f), options(opts)
    {
        reset(x0);
    }
    ITP(Func& f, Bounds x0, Bounds f0, const Options& opts)
        : func(f), options(opts)
    {
        reset(x0, f0);
    }

    const Bounds& bracket() const noexcept { return bounds; }
    const Bounds& values() const noexcept { return fvals; }

    void reset(Bounds x0, Bounds f0){
        bounds = x0;
        fvals = f0;
        r0 = bounds.upper-bounds.lower;
        kappa = 0.2/r0;
    }
    Status reset(Bounds x0){
        const Result fl = func(x0.lower);
        if(!fl.success()){
            spdlog::error("ITP::reset: f({}) failed with status: {}", x0.lower, fl.status);
            return Status::failure;
        }
        const Result fu = func(x0.upper);
        if(!fu.success()){
            spdlog::error("ITP::reset: f({}) failed with status: {}", x0.upper, fu.status);
            return Status::failure;
        }
        reset(x0, {.lower=fl, .upper=fu});
        return Status::success;
    }
    Status iterate();
    Result<double, Status> find_root();
};

template<ScalarFunction F>
Status ITP<F>::iterate(){
    const double bisection = 0.5*(bounds.upper+bounds.lower);
    const double regula_falsi = (fvals.upper*bounds.lower - fvals.lower*bounds.upper)/(fvals.upper - fvals.lower);
    const double diff = bisection-regula_falsi;
    const double dir = std::copysign(1,diff);
    const double width = bounds.upper-bounds.lower;
    const double delta = kappa*width*width;
    const double r = r0 - 0.5*width;

    double new_bound = 0;
    if(std::abs(diff) <= delta){ new_bound = bisection; }
    else if(std::abs(diff) - delta <= r){ new_bound = regula_falsi + dir*delta; }
    else{ new_bound = bisection - dir*r; }

    const Result f_eval = func(new_bound);
    if(!f_eval.success()){
        spdlog::error("ITP::iterate: f({}) failed with status: {}", new_bound, f_eval.status);
        return Status::failure;
    }

    r0 *= 0.5;

    if(f_eval == 0.0){
        spdlog::warn("ITP::iterate: exact root found at x = {}", new_bound);
        bounds.upper = new_bound;
        bounds.lower = new_bound;
        fvals.upper = 0;
        fvals.lower = 0;
    }
    else if(std::signbit(f_eval) == std::signbit(fvals.upper)){
        bounds.upper = new_bound;
        fvals.upper = f_eval;
    }
    else{
        bounds.lower = new_bound;
        fvals.lower = f_eval;
    }
    return Status::success;
}

template<ScalarFunction F>
Result<double, Status> ITP<F>::find_root(){
    if(bounds.upper-bounds.lower < options.tol){
        const double x_root = (bounds.upper+bounds.lower)/2;
        spdlog::warn("ITP::find_root: Root already found x={}, f(x) between {} and {}",x_root, fvals.lower, fvals.upper);
        return {.payload=x_root, .status=Status::success};
    }
    for(unsigned int iter=0; iter<options.max_iter; ++iter){
        const Status status = iterate();
        if(status != Status::success){
            spdlog::error("ITP::find_root: failed with status: {}", status);
            return {.status=status};
        }
        if(bounds.upper-bounds.lower < options.tol){
            const double x_root = (bounds.upper+bounds.lower)/2;
            spdlog::info("ITP::find_root: Root found at x={}, f(x) between {} and {}",x_root, fvals.lower, fvals.upper);
            return {.payload=x_root, .status=Status::success};
        }
    }
    spdlog::error("ITP::find_root: reached max_iter before convergence");
    return {.status=Status::max_iter_reached};
}

}}}
