#pragma once

#include <array>

#include "spdlog/spdlog.h"

#include "Cataclysmic_Variable.hh"
#include "integration.hh"
#include "root_finding.hh"

namespace mcvspec {
using integration::Integrator;


template<AccretionEquation Equation, Integrator IntegratorType>
inline double find_landing_coordinate(
    const Equation& hydro_eq,
    IntegratorType& integrator,
    const double shock_coordinate
){
    typename Equation::State state{};
    double shock_entropy = hydro_eq.shock_boundary(shock_coordinate, state);
    integrator.reset(shock_entropy, 0.0, state);

    integration::Status status = integration::Status::success;
    while(integrator.coordinate()/shock_entropy > 1e-2 && status==integration::Status::success){
         status=integrator.step();
    }
    if(status != integration::Status::success){
        spdlog::warn("Integration failed with status {}", static_cast<int>(status));
        return -1;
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
        return -1;
    }
    integrator.step();
    integrator.dydt(slope);
    double landing = integrator.state()[0] - slope[0]*integrator.coordinate();
    return landing;
}

}
