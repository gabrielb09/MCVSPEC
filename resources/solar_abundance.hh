#pragma once

#include <array>

#include "abundance.hh"

namespace mcvspec{ namespace abundance {

struct lodders{
    static constexpr std::array<double, 30> atomic_mass = {
         1.007845,                                                                                                      4.002439,
         6.940047, 9.012183,                                         10.81176, 12.01039, 14.00532, 15.99904, 18.99840, 20.12764 ,
        22.98977 , 24.30498,                                         26.98154, 28.08538, 30.97376, 32.06388, 35.45284, 36.27536 ,
        39.09947 , 40.07802, 44.95591, 47.86688, 50.94147, 51.99612, 54.93804, 55.84514, 58.93319, 58.69335, 63.54556, 65.37777
    };
    static constexpr std::array<double, 30> abundance = {
        1, 8.36e-2, 1.10e-11, 1.62e-11, 5.01e-10, 3.24e-4, 9.55e-5, 5.75e-4,
        2.51e-8, 1.41e-4, 1.95e-6, 3.80e-5, 2.69e-6, 3.63e-5, 2.75e-7, 1.45e-5,
        2.69e-7, 3.16e-6, 1.23e-7, 2.24e-6, 1.35e-9, 9.33e-8, 7.76e-9, 5.50e-7,
        3.31e-7, 3.24e-5, 8.91e-8, 1.74e-6, 1.74e-8, 3.55e-8
    };

    static constexpr std::size_t size = abundance.size();

    static constexpr auto hydrogen = composition_consts<lodders>(1, 1);
    static constexpr auto helium = composition_consts<lodders>(2, 2);
    static constexpr auto metals = composition_consts<lodders>(3, size);
};

}}
