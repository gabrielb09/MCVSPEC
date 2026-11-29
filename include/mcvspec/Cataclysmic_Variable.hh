#pragma once

#include <cassert>
#include <optional>
#include <utility>
#include <vector>

#include "geometry.hh"
#include "gaunt.hh"
#include "mass_radius.hh"
#include "newton.hh"
#include "rk45.hh"

namespace mcvspec{

template<ColumnGeometry Geometry>
struct AccretionColumn{
    double accretion_rate;
    double footprint_area;
    double metallicity;
    Geometry geomtry;
    double specific_accretion_rate() const noexcept {
        return accretion_rate/footprint_area;
    }
};

struct WhiteDwarf {
    const double mass;
    const double radius;
    std::optional<double> b_field;
    const double spin_period;
    const double corotation_radius;

    explicit WhiteDwarf(
        double mass,
        double p_spin,
        std::optional<double> b_field = std::nullopt
    )
        : mass(mass),
        radius(mass_to_radius(mass)),
        b_field(b),
        spin_period(p_spin),
        corotation_radius(std::cbrt(grav_const*mass*spin_period*spin_period/(4*pi*pi))),
    {}

    static double mass_to_radius(double mass){
        assert(mass > white_dwarf_mass.front());
        assert(mass < white_dwarf_mass.back());
        std::size_t left_ind = 0;
        std::size_t right_ind = white_dwarf_mass.size()-1;
        while(right_ind-left_ind > 1){
            const std::size_t i = left_ind + (right_ind - left_ind)/2;
            if(mass>white_dwarf_mass[i]){
                left_ind = i;
            }
            else{
                right_ind = i;
            }
        }
        const double delta_r = white_dwarf_radius[right_ind]-white_dwarf_radius[left_ind];
        const double delta_m = white_dwarf_mass[right_ind]-white_dwarf_mass[left_ind];
        return white_dwarf_radius[left_ind] + (delta_r/delta_m)*(mass-white_dwarf_mass[left_ind]);
    };

    double luminosity_to_accretion_rate(double luminosity) const noexcept {
        assert(luminosity>0);
        return luminosity/(grav_const*mass/radius);
    }

};

enum class SystemType{
    polar=0,
    intermediate_polar=1
};

template<SystemType type, ColumnGeometry Geometry>
struct MagneticCataclysmicVariable {
    WhiteDwarf white_dwarf;
    AccretionColumn<Geometry> column;
    std::optional<double> truncation_radius;
    static constexpr SystemType system_type = type;

    MagneticCataclysmicVariable(
        WhiteDwarf wd,
        AccretionColumn<Geometry> col,
        double r_m
    )
    requires (type == SystemType::intermediate_polar)
        :white_dwarf(std::move(wd)),
        column(std::move(col)),
        truncation_radius(r_m)
    {
        assert((0<corotation_ratio)&(corotation_ratio<=1));
        white_dwarf.b_field = spherical_accretion_b_field(white_dwarf, column, *truncation_radius);
    }

    MagneticCataclysmicVariable(
        WhiteDwarf wd,
        AccretionColumn<Geometry> col
    )
    requires (type == SystemType::intermediate_polar)
        : white_dwarf(std::move(wd)),
          column(std::move(col)),
          truncation_radius(spherical_accretion_mag_radius(white_dwarf, column))
    {}

    MagneticCataclysmicVariable(
        WhiteDwarf wd,
        AccretionColumn<Geometry> col
    )
    requires (type == SystemType::polar)
        : white_dwarf(std::move(wd)),
          column(std::move(col)),
          truncation_radius(std::nullopt)
    {}

    static double spherical_accretion_b_field(
        const WhiteDwarf& wd,
        const AccretionColumn<Geometry>& col,
        double mag_radius,
        double sin2_colat
    ){
        constexpr double f = sphere_to_disk;
        const double r_m = mag_radius/wd.radius;
        const double rm2 = r_m*r_m;
        const double rm7 = rm2*rm2*rm2*r_m;
        const double rwd2 = wd.radius*wd.radius;
        const double rwd5 = wd.radius*rwd2*rwd2;

        const double x = 2*col.accretion_rate*(4 - 3*sin2_colat)/(4-3*sin2_colat*r_m);
        return f*f*std::sqrt(x*std::sqrt((2/f)*grav_const*wd.mass*rm7/rwd5));
    }

    static double spherical_accretion_b_field(
        const WhiteDwarf& wd,
        const AccretionColumn<Geometry>& col,
        double mag_radius
    )
    requires std::same_as<Geometry, DipoleGeometry>
    {
        return spherical_accretion_b_field(wd,col,mag_radius,col.geometry.u);
    }

    static double spherical_accretion_mag_radius(
        const WhiteDwarf& wd,
        const AccretionColumn<Geometry>& col,
        double sin2_colat
    ){
        using root_finding::newton::find_root;
        constexpr double f = sphere_to_disk;
        constexpr double f7 = f*f*f*f*f*f*f;

        const double rwd2  = wd.radius*wd.radius;
        const double rwd5 = rwd2*rwd2*wd.radius;
        const double b2 = wd.b_field*wd.b_field;
        const double b4 = b2*b2;
        const double geo = 4-3*sin2_colat;
        const double mdot2 = col.accretion_rate*col.accretion_rate;

        const double a = b4*rwd5/(8*f7*grav_const*wd.mass*mdot2*geo*geo);

        auto root_err = [a, sin2_colat](const double r){
            const double r2 = r*r;
            const double r7 = r2*r2*r2*r;
            const double geo = (4-3*sin2_colat*r);
            return r7 - a*geo*geo;
        };
        auto derr_dr = [a, sin2_colat](const double r){
            const double r2 = r*r;
            const double r6 = r2*r2*r2;
            const double geo = (4-3*sin2_colat*r);
            return 7*r6 + 6*sin2_colat*a*geo;
        };

        root_finding::Options opts{.tol=1e-4};
        return find_root(root_err, derr_dr, std::pow(a, 1.0/7.0), opts)*wd.radius;
    }

    static double spherical_accretion_mag_radius(
        const WhiteDwarf& wd,
        const AccretionColumn<Geometry>& col,
    )
    requires std::same_as<Geometry, DipoleGeometry>
    {
        return spherical_accretion_mag_radius(wd, col, col.geometry.u);
    }
};

}
