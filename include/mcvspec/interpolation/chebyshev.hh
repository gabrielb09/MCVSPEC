#pragma once

#include <array>
#include <cassert>

#include "spdlog/spdlog.h"

#include "constants.hh"
#include "root_finding.hh"
#include "status.hh"

namespace mcvspec { namespace interpolation { namespace chebyshev {

template<unsigned int order>
constexpr std::array<double, order+1> nodes(){
    std::array<double, order+1> result{};
    for(unsigned int i = 0; i < (order+1)/2; ++i) {
        result[i] = constexpr_cospi_twelve(static_cast<double>(12*i)/order);
        result[order-i] = -result[i];
    }
    return result;
}

template<unsigned int order>
constexpr std::array<std::array<double, order+1>, order+1> transform() {
    std::array<std::array<double, order+1>, order+1> transformation{};

    if constexpr (order == 0) {
        transformation[0][0] = 1.0;
        return transformation;
    }

    constexpr auto nodes = chebyshev::nodes<order>();
    for (unsigned int i = 0; i <= order; ++i){
        const double wi = (i==0||i==order) ? 0.5 : 1.0;
        for (unsigned int j = 0; j <= order; ++j) {
            const double wj = (j==0||j==order) ? 0.5 : 1.0;
            std::size_t index = (i*j)%(2*order);
            if (index > order) { index = 2*order - index; }

            transformation[i][j] = (2.0/order)*wi*wj*nodes[index];
        }
    }
    return transformation;
}

template<std::size_t size>
constexpr double eval(
    const std::array<double, size>& coeffs,
    double t
){
    static_assert(size>0);
    double b1 = 0.0;
    double b2 = 0.0;

    for (std::size_t i = size-1; i > 0; --i) {
        const double b0 = coeffs[i] + 2.0*t*b1 - b2;
        b2 = b1;
        b1 = b0;
    }
        return coeffs[0] + t*b1 - b2;
}


template<std::size_t size>
constexpr std::array<double, size-1> derivative(
    const std::array<double, size>& coeffs
){
    static_assert(size > 1);

    std::array<double, size-1> deriv;
    deriv[size-2] = 2.0*(size-1)*coeffs[size-1];
    if constexpr (size>2){
        deriv[size-3] = 2.0*(size-2)*coeffs[size-2];
    }
    if constexpr (size>3){
        for(int i=deriv.size()-3; i>=0; --i){
            deriv[i] = 2*(i+1)*coeffs[i+1] + deriv[i+2];
        }
    }

    deriv[0] *= 0.5;

    return deriv;
}

template<std::size_t size>
constexpr std::array<double, size-2> second_derivative(
    const std::array<double, size>& coeffs
){
    static_assert(size > 2);

    std::array<double, size-2> deriv;
    std::array<double, 2> sum{};

    constexpr int n = size-3;

    sum[n%2] = (n+2)*coeffs[n+2];
    deriv[n] = 4.0*(n+1)*sum[n%2];

    if constexpr (size > 3) {
        sum[(n-1)%2] = (n+1)*coeffs[n+1];
        deriv[n-1] = 4.0*n*sum[(n-1)%2];
    }

    if constexpr (size > 4) {
        for (int i = n-2; i >= 0; --i) {
            double& s = sum[i%2];
            s += (i+2)*coeffs[i+2];
            deriv[i] = 4.0*(i+1)*s + deriv[i+2];
        }
    }

    deriv[0] *= 0.5;

    return deriv;
}

inline unsigned int quadratic_roots(
    const std::array<double, 3>& coeffs,
    std::array<double, 2>& roots
) {
    assert(coeffs[2]!=0);

    const double a = 2.0*coeffs[2];
    const double b = coeffs[1];
    const double c = coeffs[0]-coeffs[2];

    const double discrim = b*b - 4*a*c;

    if (discrim <= 0) { return 0; }

    // compute the numerator for the root that does not have a term that goes like b-b
    // this avoids b-b cancellation when b>>4ac
    const double numerator = -0.5*(b + std::copysign(std::sqrt(discrim), b));

    double first_root = numerator/a;
    double second_root = c/numerator;
    if (first_root > second_root) { std::swap(first_root, second_root); }

    unsigned int n_roots = 0;

    if(std::abs(first_root)<=1){
        roots[n_roots++] = first_root;
    }

    if(std::abs(second_root)<=1){
        roots[n_roots++] = second_root;
    }

    return n_roots;
}

template<std::size_t size>
constexpr double curvature_upper_limit(
    const std::array<double, size>& coeffs
) {
    if constexpr (size<3) {
        return 0.0;
    }
    double bound = 0.0;
    const auto second_deriv = second_derivative(coeffs);
    for(double a : second_deriv){
        bound += std::abs(a);
    }
    return bound;
}

constexpr Result<int, GenericStatus> monotonic_direction(
    double ti,
    double tf,
    double fi,
    double ff,
    double max_curvature
) {
    const double dt = tf-ti;
    const double df = ff-fi;
    const double bound = 0.5*max_curvature*dt*dt;

    if (df >  bound) { return {.payload= 1, .status=GenericStatus::success}; }
    if (df < -bound) { return {.payload=-1, .status=GenericStatus::success}; }
    spdlog::info("Function is not monotonic");
    return {.status=GenericStatus::failure};
}

template<unsigned int order>
class Chebyshev {

private:
    static constexpr std::array<double, order+1> nodes = chebyshev::nodes<order>();
    static constexpr std::array<std::array<double, order+1>, order+1> transform = chebyshev::transform<order>();
    static constexpr unsigned int max_domains = order>0 ? order : 1;

    std::array<double, order+1> samples{};
    std::array<double, order+1> coefficients{};
    std::array<double, max_domains+1> boundaries{};
    unsigned int n_domains = 1;
    double midpoint;
    double half_width;

public:
    template<ScalarFunction Func>
    Chebyshev(const Func& func, double lower, double upper)
        : midpoint(0.5*(upper + lower)),
        half_width(0.5*(upper - lower))
    {
        assert(lower<upper);

        for (unsigned int i = 0; i <= order; ++i) {
            samples[i] = func(midpoint + half_width*nodes[i]);
        }
        for (unsigned int i = 0; i <= order; ++i) {
            for (unsigned int j = 0; j <= order; ++j) {
                coefficients[i] += transform[i][j]*samples[j];
            }
        }
    };

    unsigned int domains() const {
        return n_domains;
    }
    double operator()(double x) const {
        return chebyshev::eval(coefficients, (x-midpoint)/half_width);
    }

};

}}}
