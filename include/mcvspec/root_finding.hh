#pragma once

#include <concepts>

#include "status.hh"

namespace mcvspec{

template<typename T>
concept ScalarFunction =
    requires(const T& func, double x) {
        requires Status<decltype(func(x).status)>;
        { func(x) } -> std::same_as<Result<double, decltype(func(x).status)>>;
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

struct FunctionBounds{
    Bounds x;
    Bounds f;
};

struct Options{
    double tol;
    unsigned int max_iter;
};

}}
