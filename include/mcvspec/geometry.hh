#pragma once

#include <concepts>


namespace mcvspec{

struct GeometryState {
    double area_scale;
    double longitudinal_scale;
    double convergence;
    double radial_projection;
    double radius;
};

template<typename T>
concept ColumnGeometry = requires(const T& geometry, double w) {
    { geometry(w) } -> std::same_as<GeometryState>;
    { geometry.flow_coordinate(r) } -> std::same_as<double>;
    { geometry.surface_coordinate() } -> std::same_as<double>;
};

}
