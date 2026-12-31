#pragma once

#include "spdlog/spdlog.h"

#include "cataclysmic_variable.hh"
#include "integration.hh"
#include "root_finders/itp.hh"
#include "root_finders/parabolic_bracket.hh"
#include "root_finding.hh"
#include "status.hh"

namespace mcvspec {

template<AccretionIntegrator Integrator>
inline Result<double, integration::Status> find_base_coordinate(
    Integrator& integrator,
    const double shock_coordinate
){
    using Result = mcvspec::Result<double, integration::Status>;
    typename Integrator::State state{};
    double shock_entropy = integrator.system.shock_boundary(shock_coordinate, state);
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
    typename Integrator::State slope{};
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

template<AccretionIntegrator Integrator>
inline Result<double, integration::Status> find_base_height(
    Integrator& integrator,
    const double shock_height
){
    using Result = mcvspec::Result<double, integration::Status>;
    const auto geo = integrator.system.geometry;
    const double shock_coord = geo.flow_coordinate(1.0 + shock_height);
    Result res = find_base_coordinate(integrator, shock_coord);
    const double base_height = geo.radial_coordinate(res.payload) - 1.0;
    res.payload = base_height;
    return res;
}

// find shock height with ipt
template<AccretionIntegrator Integrator>
inline Result<double, root_finding::Status> find_shock_height(
    Integrator& integrator,
    const root_finding::Options opts
){
    using root_finding::itp::ITP;
    using Result = mcvspec::Result<double, root_finding::Status>;

    const auto base_height = [&](double hs){
        return find_base_height(integrator, hs);
    };

    auto bracket = root_finding::bracket_root(base_height, 0., 0.01, opts);
    ITP RootFinder(base_height, bracket.payload.x, bracket.payload.f, opts);
    return RootFinder.find_root();

}

}
