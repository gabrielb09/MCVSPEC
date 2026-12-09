#pragma once

#include <concepts>

namespace mcvspec{

template<typename T>
concept ScalarFunction =
    requires(const T& func, double x) {
        { func(x) } -> std::same_as<double&>;
    };

namespace root_finding{

enum class Status{
    success=0,
    failure=1,
    max_iter_reached=2,
    no_solution=3
};

struct Bounds{
    double upper, lower;
};

struct Options{
    double tol;
    unsigned int max_iter;
};

}}
