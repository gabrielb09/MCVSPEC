#pragma once

#include <cassert>

#include "geometry.hh"

namespace mcvspec{ namespace geometry {

struct CylindricalGeometry {
    constexpr GeometryState operator()(double w) const noexcept {
        return {
            .area_scale = 1.0,
            .longitudinal_scale = 1.0,
            .convergence = 0.0,
            .radial_projection = -1.0,
            .radius = 1.0 - w
        };
    }

    constexpr double flow_coordinate(double r) const noexcept {
        return 1.0-r;
    }

    constexpr double surface_coordinate() const noexcept {
        return 0.0;
    }
};

static_assert(ColumnGeometry<CylindricalGeometry>);

}}
