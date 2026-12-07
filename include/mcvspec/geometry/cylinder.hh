#pragma once

#include <cassert>

#include "geometry.hh"

namespace mcvspec{ namespace geometry {

struct CylindricalGeometry {
    static constexpr double surface_coordinate = 0.0;
    static constexpr double surface_area_scale = 1.0;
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
};

static_assert(ColumnGeometry<CylindricalGeometry>);

}}
