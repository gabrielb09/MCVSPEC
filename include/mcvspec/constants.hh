#pragma once

#include <cassert>
#include <numbers>
#include <stdexcept>

namespace mcvspec {

// physical constants
constexpr double pi = std::numbers::pi;
constexpr double sqrt2 = std::numbers::sqrt2;
constexpr double sqrt3 = std::numbers::sqrt3;
constexpr double inv_sqrt2 = 1.0/sqrt2;
constexpr double inv_sqrt3 = std::numbers::inv_sqrt3;
constexpr double c = 2.99792458e10; // cm/s
constexpr double m_e = 9.109383713928e-28; // grams
constexpr double m_p = 1.67262192595e-24; // grams
constexpr double m_sol = 1.989100e+33; // grams
constexpr double r_sol = 6.9599e10; // cm
constexpr double grav_const = 6.672590e-8; // dyn cm^2 g^-2
constexpr double k_b = 1.380658e-16; // erg/K
constexpr double k_b_keV = 8.617333262e-8; // keV/K
constexpr double planck_const = 6.62607015e-27; // erg s
constexpr double hbar = planck_const/(2*pi);
constexpr double alpha = 7.2973525643e-3;
constexpr double e_sqr = alpha*hbar*c;
constexpr double sqrt_pi_ = 1.7724538509055159;
constexpr double sqrt_m_e_ = 3.0181755604881569e-14;
constexpr double bremss_coeff = (alpha*e_sqr*e_sqr/(c*c))*(16.0/(3*m_e))*sqrt2*sqrt_pi_*inv_sqrt3/sqrt_m_e_;
constexpr double cyclotron_coeff = 8.07e-2/(k_b*k_b);
constexpr double exchange_coeff = 4*e_sqr*e_sqr*sqrt2*sqrt_pi_*sqrt_m_e_;
constexpr double coulomb_log_coeff = 2*m_e/(pi*alpha*c*hbar*hbar*hbar);
constexpr double sphere_to_disk = 2.0;

// conversion factors
constexpr double erg_to_kev = 6.241509074461e8;
constexpr double amu =  1.6605390689252e-24; // mass of amu in grams
constexpr double pc_to_cm = 3.0856775814913673e18;
constexpr double ryd_to_erg = 2.1798723611035845e-11; // rydberg energy unit in ergs

template<unsigned int order>
constexpr double cos_taylor_(double cos_x0, double sin_x0, double dx){
    // expansion of cos(x*pi/12) about a point defined by cos_x0 and sin_x0
    if(dx==0){ return cos_x0;}

    const double delta = pi*dx/12;

    double even_terms = 1.0;
    double even_term = 1.0;
    double odd_terms = delta;
    double odd_term = delta;

    for(unsigned int k=1; k<order/2; ++k){
        even_term *= -1*delta*delta/((2*k)*(2*k-1));
        even_terms += even_term;
        if (2*k+1 <= order) {
            odd_term *= -1*delta*delta/((2*k+1)*(2*k));
            odd_terms += odd_term;
        }
    }

    return cos_x0*even_terms - sin_x0*odd_terms;
}

// need a constexpr to compute cos(x) until c++26
constexpr double constexpr_cospi_twelve(double x) {
    // computes cos(x*pi/12) over first quadrant
    assert((0<=x)&&(x<=6));

    if(x==0){ return 1.0; }
    if(x<2){
        return cos_taylor_<12>((sqrt3+1)/(2*sqrt2), (sqrt3-1)/(2*sqrt2), x-1);
    }
    if(x==2){
        return sqrt3/2;
    }
    if(x<4){
        return cos_taylor_<12>(inv_sqrt2, inv_sqrt2, x-3);
    }
    if(x==4){
        return 0.5;
    }
    if(x<6){
        return cos_taylor_<12>((sqrt3-1)/(2*sqrt2), (sqrt3+1)/(2*sqrt2), x-5);
    }
    if(x==6){
        return 0.0;
    }
    else{
        throw std::invalid_argument(
            "this computes cos(x*pi/12) for 0<=x<=6 (0->pi/2) "
        );
        return -1.0;
    }
}

}
