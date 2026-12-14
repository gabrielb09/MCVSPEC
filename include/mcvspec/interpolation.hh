#pragma once

#include <cassert>
#include <numbers>

#include "constants.hh"
#include "root_finding.hh"

namespace mcvspec { namespace interpolation {

// need a constexpr to compute cos(x) until c++26
constexpr double constexpr_cos_pix(double x) {
    // computes cos(x*pi)
    assert((0<=x)&&(x<=0.5));
    if(x==0){ return 1.0; }
    if(x==1.0/6.0){ return std::numbers::sqrt3/2; }
    if(x==1.0/4.0){ return std::numbers::sqrt2/2; }
    if(x==1.0/3.0){ return 1.0/2.0; }
    if(x==1.0/2.0){ return 0.0; }

    // otherwise do a 24th order taylor expansion which gets us to FPP
    const double t = pi*x;
    const double t2 = t*t;

    double term = 1.0;
    double sum = 1.0;

    for (int k = 1; k <= 12; ++k) {
        term *= -t2/((2*k-1)*(2*k));
        sum += term;
    }
    return sum;
}

template<unsigned int order>
constexpr std::array<double, order+1> chebyshev_nodes(){
    std::array<double, order+1> result{};
    for(unsigned int i = 0; i < (order+1)/2; ++i) {
        result[i] = constexpr_cos_pix(static_cast<double>(i)/order);
        result[order-i] = -result[i];
    }
    return result;
}

template<unsigned int order>
constexpr std::array<std::array<double, order+1>, order+1> chebyshev_transform() {
    std::array<std::array<double, order+1>, order+1> transformation{};

    if constexpr (order == 0) {
        transformation[0][0] = 1.0;
        return transformation;
    }

    constexpr auto nodes = chebyshev_nodes<order>();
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

template<unsigned int order>
class Chebyshev {

private:
    static constexpr std::array<double, order+1> nodes = chebyshev_nodes<order>();
    static constexpr std::array<std::array<double, order+1>, order+1> transform = chebyshev_transform<order>();
    std::array<double, order+1> coefficients{};
    double midpoint;
    double half_width;

public:
    template<ScalarFunction Func>
    Chebyshev(const Func& func, double lower, double upper)
        : midpoint(0.5*(upper + lower)),
        half_width(0.5*(upper - lower))
    {
        assert(lower<upper);

        std::array<double, order+1> samples{};

        for (unsigned int i = 0; i <= order; ++i) {
            samples[i] = func(midpoint + half_width*nodes[i]);
        }
        for (unsigned int i = 0; i <= order; ++i) {
            for (unsigned int j = 0; j <= order; ++j) {
                coefficients[i] += transform[i][j]*samples[j];
            }
        }
    };

    double operator()(double x) const {
        const double t = (x-midpoint)/half_width;
        assert(-1.0 <= t && t <= 1.0);

        double b1 = 0.0;
        double b2 = 0.0;

        for (unsigned int k = order; k > 0; --k) {
            const double b0 = coefficients[k] + 2.0*t*b1 - b2;
            b2 = b1;
            b1 = b0;
        }
            return coefficients[0] + t*b1 - b2;
    }
};

}}
