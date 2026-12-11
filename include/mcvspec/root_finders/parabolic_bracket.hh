#pragma once

#include <array>
#include <cassert>

#include "spdlog/spdlog.h"

#include "root_finding.hh"

namespace mcvspec { namespace root_finding {

// Bracket a function with a quadratic approximation
// assumes that function is concave down
template<ScalarFunction Function>
inline Result<FunctionBounds, Status> bracket_root(
    Function& func,
    const double x0,
    const double dx0,
    const Options opts
){
    assert(dx0>0);
    using Result = mcvspec::Result<FunctionBounds, Status>;

    std::array<double, 3> x;
    std::array<double, 3> f;

    x[0] = x0;
    x[1] = x0+dx0;
    x[2] = x0+2*dx0;

    // startup: populate f(x) array and check for any inadvertant root crossing
    // or zeros along the way
    auto res = func(x[0]);
    if(!res.success()){ return Result{.status=Status::failure}; }
    f[0] = res.payload;
    for(std::size_t i=1; i<3; ++i){
        res = func(x[i]);
        if(!res.success()){ return Result{.status=Status::failure}; }
        f[i] = res.payload;
        if(f[i] > 0){
            spdlog::info("bracket_root: Bracketed function: {} < root < {}", x[i-1], x[i]);
            spdlog::info("bracket_root: Bracketed function: {} < f(x) < {}", f[i-1], f[i]);
            FunctionBounds bounds{
                .x={.upper=x[i], .lower=x[i-1]},
                .f={.upper=f[i], .lower=f[i-1]}
            };
            return Result{
                .payload = bounds,
                .status = Status::success
            };
        }
        if(f[i]==0){
            spdlog::warn("bracket_root: Found root while bracketing!");
            FunctionBounds bounds{
                .x={.upper=x[i], .lower=x[i]},
                .f={.upper=f[i], .lower=f[i]}
            };
            return Result{
                .payload = bounds,
                .status = Status::success
            };
        }
    }


    // main loop: use existing 3 points to identify a quadratic vertex and
    // advance to that point. Might sample midpoint between existing interval
    // if update is too small
    for(unsigned int iter=0; iter < opts.max_iter; ++iter){
        const double dx1 = x[1] - x[0];
        const double dx2 = x[2] - x[1];
        const double df_dx1 = (f[1]-f[0])/dx1;
        const double df_dx2 = (f[2]-f[1])/dx2;
        const double upper_lim1 = f[1] + df_dx1*dx2;
        const double upper_lim2 = f[1] - df_dx2*dx1;

        // check if the maximum is braketed and if the upper limit on the max
        // is < 0 (no solution exists)
        // upper limit can be found bc function is concave down
        if((df_dx2<=0)&&(std::max(upper_lim1, upper_lim2) < 0)){
            spdlog::error("bracket_root: Upper limit of f(x) is negative!");
            return Result{.status=root_finding::Status::no_solution};
        }

        // if a solution could be found, target maximum of quadratic approx
        double x_new;
        if(df_dx2 > df_dx1){
            spdlog::error("bracket_root: f(x) is not concave down!");
            return Result{.status = root_finding::Status::failure};
        }
        if(df_dx2 == df_dx1){
            spdlog::warn("bracket_root: f(x) appears perfectly linear");
            x_new = x[1] - f[1]/df_dx2;
        }
        else if(df_dx2 < df_dx1){
            x_new = x[1] - 0.5*(dx2*df_dx1 + dx1*df_dx2)/(df_dx2-df_dx1);
        }
        else{
            spdlog::error("bracket_root: NaN encountered in bracketing");
            return Result{.status = root_finding::Status::failure};
        }

        // make sure hs_new is not too close to any of the previous shock heights
        // if it is, sample midpoint of interval with larger slope to reduce upper limit
        if((std::abs(x_new - x[0]) < opts.tol)||
           (std::abs(x_new - x[1]) < opts.tol)||
           (std::abs(x_new - x[2]) < opts.tol))
        {
            spdlog::info("bracket_root: "
                "Quadratic vertex is close to an existing sample, "
                "selecting midpoint instead."
            );
            if(upper_lim2 > upper_lim1){
                x_new = 0.5*(x[0] + x[1]);
            }
            else{
                x_new = 0.5*(x[1] + x[2]);
            }
        }

        // make sure we dont jump too far ahead, outside of the range where our
        // quadratic approximation is valid
        x_new = std::min(x_new, x[2] + 4*dx2);


        auto res = func(x_new);
        if(!res.success()){ return Result{.status=root_finding::Status::failure}; }
        const double f_new = res.payload;
        // root has been bracketed, find and return correct bracket
        if(f_new >= 0){
            Bounds xbounds{.upper = x_new};
            Bounds fbounds{.upper = f_new};
            if(f_new==0){
                spdlog::warn("bracket_root: Found exact shock height while bracketing!");
                xbounds.lower = x_new; fbounds.lower = f_new;
            }
            else if(f_new > f[2]){
                xbounds.lower = x[2]; fbounds.lower = f[2];
            }
            else if(f_new > f[1]){
                xbounds.lower = x[1]; fbounds.lower = f[1];
            }
            else if(f_new > f[0]){
                xbounds.lower = x[0]; fbounds.lower = f[0];
            }
            else{
                // we should never reach here, would require all three points to be
                // on the wrong side of the f(x) curve
                spdlog::error("bracket_root: Overshot the root while bracketing f(x)");
                xbounds.lower = f_new; fbounds.lower = f_new;
                FunctionBounds bounds{.x=xbounds, .f=fbounds};
                return Result{.payload=bounds, .status=root_finding::Status::failure};
            }
            spdlog::info(
                "bracket_root: Bracketed f(x): {} < root < {}",
                xbounds.lower,
                xbounds.upper
            );
            spdlog::info("bracket_root: Bracketed f(x): {} < f(x) < {}",
                fbounds.lower,
                fbounds.upper
            );
            FunctionBounds bounds{.x=xbounds, .f=fbounds};
            return Result{.payload=bounds, .status=root_finding::Status::success};
        }

        // if no bracket found, insert x_new into appropriate place in array
        if(x_new > x[2]){
            x = {x[1], x[2], x_new};
            f = {f[1], f[2], f_new};
        }
        else if(x_new > x[1]){
            if(f_new > f[1]){
                x = {x[1], x_new, x[2]};
                f = {f[1], f_new, f[2]};
            }
            else{
                x[2] = x_new;
                f[2] = f_new;
            }
        }
        else if(x_new > x[0]){
            if(f_new > f[1]){
                x = {x[0], x_new, x[1]};
                f = {f[0], f_new, f[1]};
            }
            else{
                x[0] = x_new;
                f[0] = f_new;
            }
        }
    }
    spdlog::error("bracket_root: Maximum number of iterations exceeded.");
    return Result{.status = root_finding::Status::max_iter_reached};
}

}}
