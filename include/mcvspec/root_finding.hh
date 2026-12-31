#pragma once

#include <concepts>

#include "status.hh"

namespace mcvspec{

template<typename T>
concept ScalarFunction =
    requires(const T& func, double x) {
        { func(x) } -> std::same_as<Result<double, decltype(func(x).status)>>;
    };

namespace root_finding{

enum class Status{
    success=0,
    failure=1,
    max_iter_reached=2,
    no_solution=3,
    zero_derivative=4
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


template<typename T>
concept RootFinder = ScalarFunction<typename T::Func> && requires(T& solver) {
    { solver.iterate() }  -> std::same_as<Status>;
    { solver.find_root() } -> std::same_as<Result<double, Status>>;
 };

template<typename T>
concept DerivativeRootFinder = RootFinder<T> &&
    ScalarFunction<typename T::Deriv>;

template<typename T>
concept BracketRootFinder = RootFinder<T> &&
    requires(T& solver, const Bounds& bounds, const Bounds& fvals) {
        { solver.reset(bounds) } -> std::same_as<Status>;
        { solver.reset(bounds, fvals) } -> std::same_as<void>;
    };

template<typename T>
concept OpenRootFinder = RootFinder<T> &&
    requires(T& solver, double x0, double f0) {
        { solver.reset(x0) } -> std::same_as<Status>;
        { solver.reset(x0, f0) } -> std::same_as<Status>;
    };

}}
