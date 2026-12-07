#pragma once

#include <cassert>
#include <cmath>

#include "geometry.hh"

namespace mcvspec{ namespace geometry {

struct DipoleGeometry{
    const double u;
    const double surface_coordinate;
    const double surface_area_scale;

    explicit DipoleGeometry(double u) noexcept :
        u(u),
        surface_coordinate(std::sqrt(1-u)),
        surface_area_scale(1.0/std::sqrt(4 - 3*u))
    {
        assert(u >= 0.0 && u < 1.0);
    }

    double radial_coordinate(double w) const{
        const double w2 = w*w;

        const double _w = -u*u/(64*w2*w2);
        const double _x = (u*u*u*u + 256*w2/27)/(16384*w2*w2*w2*w2);
        const double _sp = std::cbrt(-0.5*_w + std::sqrt(_x));
        const double _sm = std::cbrt(-0.5*_w - std::sqrt(_x));
        const double ssum = _sp+_sm;
        const double sdif = _sp-_sm;
        const double _y = std::sqrt(ssum*ssum + 3*sdif*sdif);

        return std::sqrt(_y-_sp-_sm) - u/(4*w2*_y);
    }

    // solves for the relevant coordinate transforms for a dipole geometry with r=1 -> stellar surface
    GeometryState operator()(double w) const{
        assert(w > 0);

        const double r = radial_coordinate(w);
        const double r2 = r*r;
        const double r3 = r2*r;
        const double r4 = r3*r;

        const double costheta = w*r2;

        const double psi2 = 1./(1+3*costheta*costheta);
        const double psi = std::sqrt(psi2);
        const double metric = r3*psi;

        return GeometryState{
            .area_scale = metric,
            .longitudinal_scale = metric,
            .convergence = -3*w*r4*psi2*psi2*(8 - 5*u*r),
            .radial_projection = -2*costheta*psi,
            .radius = r
        };
    }

    double flow_coordinate(double r) const noexcept {
        assert(r > 0);
        assert(u*r <= 1);
        return std::sqrt(1 - u*r)/(r*r);
    }

};

static_assert(ColumnGeometry<DipoleGeometry>);

}}
