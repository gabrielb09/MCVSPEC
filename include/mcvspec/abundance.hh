#pragma once

#include <cassert>

namespace mcvspec{ namespace abundance {

template<typename T>
concept AbundanceTable = requires {
    T::abundance;
    T::atomic_mass;
    T::abundance.size();
    T::atomic_mass.size();

    requires (
        T::abundance.size() == T::atomic_mass.size()
    );
};

struct CompositionPars{
    double abundance;
    double mass;
    double charge;
    double charge_squared;
    double square_charge_mass_ratio;

    CompositionPars operator*(double scale) const{
        CompositionPars out(*this);
        out.abundance *= scale;
        return out;
    }
    CompositionPars& operator*=(double scale) {
        abundance *= scale;
        return *this;
    }
    CompositionPars operator+(const CompositionPars& other) const {
        CompositionPars out(*this);
        const double al = abundance;
        const double ar = other.abundance;
        const double ao = al+ar;
        out.abundance = ao;
        out.mass = (al*mass + ar*other.mass)/ao;
        out.charge = (al*charge + ar*other.charge)/ao;
        out.charge_squared = (al*charge_squared + ar*other.charge_squared)/ao;
        out.square_charge_mass_ratio = (al*square_charge_mass_ratio + ar*other.square_charge_mass_ratio)/ao;
        return out;
    }
};

inline CompositionPars operator *(const double scale, const CompositionPars& comp) {
    return(comp*scale);
}

struct ReferenceComposition{
    CompositionPars hydrogen;
    CompositionPars helium;
    CompositionPars metals;
};

template<AbundanceTable Table>
inline constexpr ReferenceComposition reference_composition = {
    Table::hydrogen,
    Table::helium,
    Table::metals
};

template<AbundanceTable Table>
consteval CompositionPars composition_consts(int z_min, int z_max=30){
    assert(z_max<=30);
    CompositionPars pars{};

    for(int z = z_min; z <= z_max; ++z){
        const double a = Table::abundance[z-1];
        const double m = Table::atomic_mass[z-1];
        pars.abundance += a;
        pars.mass += a*m;
        pars.charge += a*z;
        pars.charge_squared += a*z*z;
        pars.square_charge_mass_ratio += a*z*z/m;
    }
    return pars;
}

}}
