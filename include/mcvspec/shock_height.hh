#pragma once

#include <array>

#include "spdlog/spdlog.h"

#include "Cataclysmic_Variable.hh"
#include "integration.hh"
#include "root_finders/itp.hh"
#include "root_finding.hh"
#include "status.hh"

namespace mcvspec {

template<AccretionEquation Equation, integration::Integrator IntegratorType>
inline Result<double, integration::Status> find_landing_coordinate(
    const Equation& hydro_eq,
    IntegratorType& integrator,
    const double shock_coordinate
){
    using Result = mcvspec::Result<double, integration::Status>;
    typename Equation::State state{};
    double shock_entropy = hydro_eq.shock_boundary(shock_coordinate, state);
    integrator.reset(shock_entropy, 0.0, state);

    integration::Status status = integration::Status::success;
    while(integrator.coordinate()/shock_entropy > 1e-2 && status==integration::Status::success){
         status=integrator.step();
    }
    if(status != integration::Status::success){
        spdlog::warn("Integration failed with status {}", static_cast<int>(status));
        return Result{.status = status};
    }

    double error = 1;
    typename Equation::State slope{};
    integrator.dydt(slope);

    double t0 = integrator.coordinate();
    double dx0 = slope[0];

    while((error > integrator.options.atol)&&(status==integration::Status::success)){
        status = integrator.step();
        integrator.dydt(slope);
        const double t = integrator.coordinate();
        const double dt = t-t0;
        const double ddx = slope[0]-dx0;
        error = 0.5*std::abs(ddx/dt)*t*t; //difference between linear and quadratic extrapolation on w
        t0 = t;
        dx0 = slope[0];
    }
    if(status != integration::Status::success){
        spdlog::warn("Integration failed with status {}", static_cast<int>(status));
        return Result{.status = status};
    }
    integrator.step();
    integrator.dydt(slope);
    double landing = integrator.state()[0] - slope[0]*integrator.coordinate();
    return Result{.payload = landing, .status = status};
}

// Bracket the shock height by maximzing the landing radius
// starting with shock at WD surface we expand outwards until
// 1. a point is found with r_l > 1.0, in which case we have bracketed the solution
// 2. the upper limit on r_l is determined to be < 1.0 in which case there is no solution
template<AccretionEquation Equation, integration::Integrator IntegratorType>
inline Result<root_finding::Bounds, root_finding::Status> bracket_shock_position(
    const Equation& hydro_eq,
    IntegratorType& integrator,
    const root_finding::Options opts,
    const double dr0=0.01
){
    assert(dr0>0);
    using root_finding::Options;
    using root_finding::Bounds;
    using Result = mcvspec::Result<root_finding::Bounds, root_finding::Status>;

    const auto& geo = hydro_eq.geometry;

    const auto landing_height = [&](double h){
        auto res = find_landing_coordinate(
            hydro_eq,
            integrator,
            geo.flow_coordinate(1.0 + h)
        );
        if(!res){
            return res;
        }
        res.payload = geo.radial_coordinate(res.payload) - 1.0;
        return res;
    };

    std::array<double, 3> shock_height;
    std::array<double, 3> base_height;

    // start up, step out by dr0, if h_b > 0 found, terminate early
    shock_height[0] = 0;
    shock_height[1] = dr0;
    shock_height[2] = 2*dr0;

    auto res = landing_height(shock_height[0]);
    if(!res){ return Result{.status=root_finding::Status::failure}; }
    base_height[0] = res.payload;
    for(std::size_t i=1; i<3; ++i){
        res = landing_height(shock_height[i]);
        if(!res){ return Result{.status=root_finding::Status::failure}; }
        base_height[i] = res.payload;
        if(base_height[i] > 0){
            spdlog::info("Bracketed shock height: {} < h_s < {}", shock_height[i-1], shock_height[i]);
            return Result{
                .payload = {.upper=shock_height[i], .lower = shock_height[i-1]},
                .status = root_finding::Status::success
            };
        }
        if(base_height[i]==0){
            spdlog::warn("Found exact shock height while bracketing!");
            return Result{
                .payload = {.upper=shock_height[i], .lower = shock_height[i]},
                .status = root_finding::Status::success
            };
        }
    }
    // main loop: at this point braket not found but do have 3 valid points
    for(unsigned int iter=0; iter < opts.max_iter; ++iter){
        const double dx1 = shock_height[1] - shock_height[0];
        const double dx2 = shock_height[2] - shock_height[1];
        const double df_dx1 = (base_height[1]-base_height[0])/dx1;
        const double df_dx2 = (base_height[2]-base_height[1])/dx2;
        const double upper_lim1 = base_height[1] + df_dx1*dx2;
        const double upper_lim2 = base_height[1] - df_dx2*dx1;

        // check if the maximum is braketed and if the upper limit on the max
        // is < 0 (no solution exists)
        // upper limit can be found bc function is concave down
        if((df_dx2<=0)&&(std::max(upper_lim1, upper_lim2) < 0)){
            spdlog::error("Upper limit of h_b(h_s) is negative!");
            return Result{.status=root_finding::Status::no_solution};
        }

        // if a solution could be found, target maximum of quadratic approx
        double hs_new;
        if(df_dx2 > df_dx1){
            spdlog::error("base height is not concave down wrt shock height!");
            return Result{.status = root_finding::Status::failure};
        }
        if(df_dx2 == df_dx1){
            spdlog::warn("base height appears perfectly linear wrt shock height");
            hs_new = shock_height[1] - base_height[1]/df_dx2;
        }
        else if(df_dx2 < df_dx1){
            hs_new = shock_height[1] - 0.5*(dx2*df_dx1 + dx1*df_dx2)/(df_dx2-df_dx1);
        }
        else{
            spdlog::error("NaN encountered in bracketing");
            return Result{.status = root_finding::Status::failure};
        }

        // make sure hs_new is not too close to any of the previous shock heights
        // if it is, sample midpoint of interval with larger slope to reduce upper limit
        if((std::abs(hs_new - shock_height[0]) < opts.tol)||
           (std::abs(hs_new - shock_height[1]) < opts.tol)||
           (std::abs(hs_new - shock_height[2]) < opts.tol))
        {
            spdlog::info(
                "Quadratic vertex is close to an existing sample, "
                "selecting midpoint instead."
            );
            if(upper_lim2 > upper_lim1){
                hs_new = 0.5*(shock_height[0] + shock_height[1]);
            }
            else{
                hs_new = 0.5*(shock_height[1] + shock_height[2]);
            }
        }

        // make sure we dont jump too far ahead, outside of the range where our
        // quadratic approximation is valid
        hs_new = std::min(hs_new, shock_height[2] + 4*dx2);


        auto res = landing_height(hs_new);
        if(!res){ return Result{.status=root_finding::Status::failure}; }
        const double hb_new = res.payload;
        if(hb_new >= 0){ // root bracketed!
            Bounds bounds{.upper = hs_new};
            if(hb_new==0){
                spdlog::warn("Found exact shock height while bracketing!");
                bounds.lower = hs_new;
            }
            else if(hs_new > shock_height[2]){
                bounds.lower = shock_height[2];
            }
            else if(hs_new > shock_height[1]){
                bounds.lower = shock_height[1];
            }
            else if(hs_new > shock_height[0]){
                bounds.lower = shock_height[0];
            }
            else{
                // we should never reach here, would require all three points to be
                // on the wrong side of the h_b(h_s) curve
                spdlog::error("Overshot the root while bracketing h_s");
                bounds.lower = hs_new;
                return Result{.payload=bounds, .status=root_finding::Status::failure};
            }
            spdlog::info("Bracketed shock height: {} < h_s < {}", bounds.lower, bounds.upper);
            return Result{.payload=bounds, .status=root_finding::Status::success};
        }

        if(hs_new > shock_height[2]){
            shock_height = {shock_height[1], shock_height[2], hs_new};
            base_height = {base_height[1], base_height[2], hb_new};
        }
        else if(hs_new > shock_height[1]){
            if(hb_new > base_height[1]){
                shock_height = {shock_height[1], hs_new, shock_height[2]};
                base_height = {base_height[1], hb_new, base_height[2]};
            }
            else{
                shock_height[2] = hs_new;
                base_height[2] = hb_new;
            }
        }
        else if(hs_new > shock_height[0]){
            if(hb_new > base_height[1]){
                shock_height = {shock_height[0], hs_new, shock_height[1]};
                base_height = {base_height[0], hb_new, base_height[1]};
            }
            else{
                shock_height[0] = hs_new;
                base_height[0] = hb_new;
            }
        }
    }
    return Result{.status = root_finding::Status::max_iter_reached};
}

// find shock height with ipt
template<AccretionEquation Equation, integration::Integrator IntegratorType>
inline Result<double, root_finding::Status> find_shock_height(
    const Equation& hydro_eq,
    IntegratorType& integrator,
    root_finding::Bounds bracket,
    const root_finding::Options opts
){
    using root_finding::itp::find_root;
    using Result = mcvspec::Result<double, root_finding::Status>;
    // TODO: add error handling to find_root

    const auto& geo = hydro_eq.geometry;
    auto landing_height = [&](double h) -> double {
        auto res = find_landing_coordinate(
            hydro_eq,
            integrator,
            geo.flow_coordinate(1.0 + h)
        );
        if(!res){
            return -1.0;
        }
        return geo.radial_coordinate(res.payload) - 1.0;
    };

    return Result{.payload=find_root(landing_height, bracket, opts)};

}

}
