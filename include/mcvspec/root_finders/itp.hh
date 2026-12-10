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

constexpr double k1 = 0.2;
constexpr double k2 = 2;
constexpr double n0 = 1;

template<ScalarFunction Func>
inline Result<double, Status> find_root(Func& func, Bounds& bounds, Bounds& fvals, const Options& opts){
    using ResultType = Result<double, Status>;

    double r0 = bounds.upper-bounds.lower;
    unsigned int iter=0;

    while(bounds.upper-bounds.lower > 2*opts.tol && iter<opts.max_iter){
        const double bisection = 0.5*(bounds.upper+bounds.lower);
        const double regula_falsi = (fvals.upper*bounds.lower - fvals.lower*bounds.upper)/(fvals.upper - fvals.lower);
        const double diff = bisection-regula_falsi;
        const double dir = std::copysign(1,diff);

        const double delta = 0.2*(bounds.upper-bounds.lower);
        const double r = r0 - 0.5*(bounds.upper-bounds.lower);

        double new_bound = 0;
        if(std::abs(diff) <= delta){ new_bound = bisection; }
        else if(std::abs(diff) - delta <= r){ new_bound = regula_falsi + dir*delta; }
        else{ new_bound = bisection - dir*r; }

        r0 *= 0.5;

        const Result new_val = func(new_bound);
        if(!new_val.success()){
            return ResultType{.status=Status::failure};
        }
        if(new_val == 0.0){
            spdlog::warn("itp::find_root: Found exact root while itterating.");
            return ResultType{.payload=new_bound, .status=Status::success};
        }
        else if(std::signbit(new_val) == std::signbit(fvals.upper)){
            bounds.upper = new_bound;
            fvals.upper = new_val;
        }
        else{
            bounds.lower = new_bound;
            fvals.lower = new_val;
        }
        ++iter;
    }
    const double x_root = (bounds.upper+bounds.lower)/2;
    spdlog::info("itp::find_root: Root found at x={} f(x)<={}", x_root, fvals.upper);
    return ResultType{.payload=x_root, .status=Status::success};
}

template<ScalarFunction Func>
inline Result<double, Status> find_root(Func& func, Bounds& bounds, const Options& opts){
    using ResultType = Result<double, Status>;

    const Result upper_eval = func(bounds.upper);
    if(!upper_eval.success()){
        return ResultType{.status=Status::failure};
    }
    const Result lower_eval = func(bounds.lower);
    if(!lower_eval.success()){
        return ResultType{.status=Status::failure};
    }
    Bounds fvals{
        .upper=upper_eval,
        .lower=lower_eval
    };
    return find_root(func, bounds, fvals, opts);
}

}}}
