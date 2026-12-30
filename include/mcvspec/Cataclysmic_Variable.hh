#pragma once

#include <cassert>
#include <cmath>
#include <optional>
#include <utility>

#include "spdlog/spdlog.h"

#include "abundance.hh"
#include "constants.hh"
#include "geometry.hh"
#include "geometry/dipole.hh"
#include "gaunt.hh"
#include "integration.hh"
#include "mass_radius.hh"
#include "newton.hh"

namespace mcvspec{

template<typename T>
concept AccretionEquation =
    DifferentialEquation<T> &&
    requires(
        const T& eq, double w,
        typename T::State& boundary,
        const typename T::State& state
    ) {
        requires ColumnGeometry<std::remove_cvref_t<decltype(eq.geometry)>>;
        { eq.shock_boundary(w, boundary) } -> std::same_as<double>;
        { eq.differential_emission_measure(w, state) } -> std::same_as<double>;
        { eq.electron_temperature(state) } -> std::same_as<double>;
    } &&
    requires(const typename T::Auxiliary& aux) {
        { aux.t }      -> std::convertible_to<const double&>;
        { aux.kT }     -> std::convertible_to<const double&>;
        { aux.dkT_dt } -> std::convertible_to<const double&>;
    };

template<typename T>
concept AccretionIntegrator =
    integration::Integrator<T> &&
    AccretionEquation<typename T::Equation>;

template<ColumnGeometry Geometry>
struct AccretionColumn{
    double accretion_rate;
    double footprint_area;
    double metallicity;
    Geometry geometry;
    double specific_accretion_rate() const noexcept {
        return accretion_rate/footprint_area;
    }
};

struct WhiteDwarf {
    const double mass;
    const double radius;
    const double b_field;
    const double spin_period;
    const double corotation_radius;

    explicit WhiteDwarf(
        double mass,
        double p_spin,
        std::optional<double> b = std::nullopt
    )
        : mass(mass),
        radius(mass_to_radius(mass)),
        b_field(b ? b.value() : 0),
        spin_period(p_spin),
        corotation_radius(std::cbrt(grav_const*mass*spin_period*spin_period/(4*pi*pi)))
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


template<ColumnGeometry Geom>
struct MagneticCataclysmicVariable {
    WhiteDwarf white_dwarf;
    AccretionColumn<Geom> column;
    std::optional<double> truncation_radius;

    MagneticCataclysmicVariable(
        WhiteDwarf wd,
        AccretionColumn<Geom> col,
        std::optional<double> r_m=std::nullopt
    )
        :white_dwarf(std::move(wd)),
        column(std::move(col)),
        truncation_radius(r_m)
    {}

    static double spherical_accretion_b_field(
        const WhiteDwarf& wd,
        const AccretionColumn<Geom>& col,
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
        const AccretionColumn<Geom>& col,
        double mag_radius
    )
    requires std::same_as<Geom, geometry::DipoleGeometry>
    {
        return spherical_accretion_b_field(wd,col,mag_radius,col.geometry.u);
    }

    static double spherical_accretion_mag_radius(
        const WhiteDwarf& wd,
        const AccretionColumn<Geom>& col,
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
        double r_m = find_root(root_err, derr_dr, std::pow(a, 1.0/7.0), opts)*wd.radius;

        if(r_m > 1.0/col.geometry.u){
            spdlog::warn(
                "R_m exceedes geometric limit for u={:.03d}, setting R_m to 1/u",
                col.geometry.u
            );
            r_m = 1.0/col.geometry.u;
        }
        else if(r_m <= 1.0){
            spdlog::error("R_m is < R_wd, consider modeling this as a non-magnetic CV");
            // TODO: propogate status upwards
        }

        return r_m;
    }

    static double spherical_accretion_mag_radius(
        const WhiteDwarf& wd,
        const AccretionColumn<Geom>& col
    )
    requires std::same_as<Geom, geometry::DipoleGeometry>
    {
        return spherical_accretion_mag_radius(wd, col, col.geometry.u);
    }
};

struct Units {
    const double length;
    const double velocity;
    const double time;
    const double mass;
    const double energy;
    const double volume;
    const double density;
    const double pressure;

    Units(const WhiteDwarf& wd, const double scaled_mdot):
        length(wd.radius),
        velocity(std::sqrt(2*grav_const*wd.mass/wd.radius)),
        time(length/velocity),
        mass(scaled_mdot*length*length*time),
        energy(mass*velocity*velocity),
        volume(length*length*length),
        density(mass/volume),
        pressure(energy/volume)
    {}
};

struct Coefficients {
    double cyclotron;
    double bremsstrahlung;
    double exchange;
};

struct Parameters {
    const double e_per_gram;
    const double inverse_truncation_radius;
    const double pressure_ratio_at_shock;
};

template<ColumnGeometry Geom>
struct TwoTempAnyGeoAccretion {
    using State = std::array<double,4>;

    struct Auxiliary{
        double t;
        double kT;
        double dkT_dt;
    };

    const Geom geometry;
    const Units units;
    const abundance::CompositionPars composition;
    Coefficients coeffs;
    const Parameters pars;

    explicit TwoTempAnyGeoAccretion(
        const MagneticCataclysmicVariable<Geom>& mcv,
        const abundance::ReferenceComposition abund,
        const double pressure_ratio=0.75
    )
        : geometry(mcv.column.geometry),
          units(mcv.white_dwarf, mcv.column.specific_accretion_rate()*mcv.column.geometry.surface_area_scale),
          composition(abund.hydrogen + abund.helium + mcv.column.metallicity*abund.metals),
          coeffs(1,1,1),
          pars{
              .e_per_gram = composition.charge/(composition.mass*amu + composition.charge*m_e),
              .inverse_truncation_radius = mcv.truncation_radius ? 1.0/mcv.truncation_radius.value() : 0.0,
              .pressure_ratio_at_shock = pressure_ratio
          }
    {
        const double a0 = geometry.surface_area_scale;
        const double j_e = pars.e_per_gram*mcv.column.specific_accretion_rate()*a0;
        const double b_sqr = mcv.white_dwarf.b_field*mcv.white_dwarf.b_field;
        const double t3 = units.time*units.time*units.time;
        coeffs.bremsstrahlung = bremss_coeff*(composition.charge_squared/composition.charge)*sqrt(j_e*j_e*j_e);
        coeffs.bremsstrahlung *= sqrt(t3*units.mass)*units.length/units.energy;
        coeffs.cyclotron = cyclotron_coeff*(composition.charge/composition.charge_squared);
        coeffs.cyclotron *= b_sqr*pow(b_sqr/(a0*mcv.column.footprint_area), 0.425)/(j_e*j_e);
        coeffs.cyclotron *= pow(a0*a0/j_e, 1.85);
        coeffs.cyclotron *= units.pressure*units.pressure*pow(units.velocity,3.85);
        coeffs.exchange = exchange_coeff*composition.square_charge_mass_ratio*sqrt(j_e*j_e*j_e*j_e*j_e);
        coeffs.exchange *= units.length*units.length*t3*sqrt(units.time/units.energy)/(units.energy*amu);
    }

    void operator()(double s, const State& y, State& dyds, Auxiliary& aux) const {
        const double& w = y[0];
        const double& x = y[1];
        const double& v = y[2];
        const double& pe = y[3];

        const GeometryState geo = geometry(w);
        const double& h = geo.longitudinal_scale;
        const double& area = geo.area_scale;
        const double mdot = 1./area;
        const double p = mdot*(x-v);

        const double ne_cgs = pars.e_per_gram*units.density*mdot/v;
        const double kT_cgs = units.pressure*pe/ne_cgs;
        const double gff = gaunt::gaunt_factor(kT_cgs);
        const double coulomb_log = 0.5*std::log(coulomb_log_coeff*kT_cgs*kT_cgs/ne_cgs);

        const double cyc = (coeffs.cyclotron/gff)*pe*pe*v*v*v*h*std::pow(v*v/h, 0.425);
        const double rad = coeffs.bremsstrahlung*gff*std::sqrt(pe*mdot*mdot*mdot/(v*v*v))*(1+cyc);
        const double exch = (coeffs.exchange*coulomb_log/(coeffs.bremsstrahlung*gff))*(composition.charge*(p-pe)/pe - 1.0)/(pe*v*h*(1+cyc)); // ratio of exchange to radiation
        const double grav = 0.5*geo.radial_projection/(geo.radius*geo.radius)/rad;
        const double conv = v*geo.convergence/(h*rad);

        dyds[0] = -1.5*p*v/(s*h*rad);
        dyds[1] = -1.5*(p/s)*(p*conv/mdot - grav);
        dyds[2] = 1.5*(p*v/s)*(2.0/mdot + 5*p*conv/mdot -3*grav)/(5*x - 8*v);
        dyds[3] = (p/s)*(1.0 - exch + 5*pe*(1.5*grav - 1.0/mdot - v*conv)/(5*x - 8*v));

        aux.t = s;
        aux.kT = erg_to_kev*kT_cgs;
        aux.dkT_dt = aux.kT*(dyds[3]/pe + dyds[2]/v + dyds[0]*geo.convergence);
    }

    double shock_boundary(const double w, State& boundary) const {
        const auto geo = geometry(w);
        double mdot = 1./geo.area_scale;
        double vff = sqrt(1./geo.radius - units.length*pars.inverse_truncation_radius);
        boundary[0] = w;
        boundary[1] = vff;
        boundary[2] = vff*0.25;
        boundary[3] = (pars.pressure_ratio_at_shock/(1+pars.pressure_ratio_at_shock))*mdot*0.75*vff;
        return mdot*0.75*vff*pow(0.25*vff/mdot, 5./3.);
    }

    double differential_emission_measure(const double s, const State& state) const {
        const double& w = state[0];
        const double& x = state[1];
        const double& v = state[2];
        const double& pe = state[3];

        const GeometryState geo = geometry(w);
        const double& h = geo.longitudinal_scale;
        const double& area = geo.area_scale;
        const double mdot = 1./area;


        const double n_e = (mdot/v)*pars.e_per_gram*units.mass;
        const double f_H = 1/composition.abundance; // abundance is relative to hydrogen
        const double n_H = (n_e/composition.charge)*f_H;

        const double ne_cgs = n_e/units.volume;
        const double kT_cgs = units.pressure*pe/ne_cgs;
        const double gff = gaunt::gaunt_factor(kT_cgs);
        const double cyc = (coeffs.cyclotron/gff)*pe*pe*v*v*v*h*std::pow(v*v/h, 0.425);
        const double rad = coeffs.bremsstrahlung*gff*std::sqrt(pe*mdot*mdot*mdot/(v*v*v))*(1+cyc);

        const double dV = std::abs(-1.5*(x-v)*v/(s*rad)); // h*area*abs(dw_ds) but area*mdot = 1

        return n_e*n_H*dV;
    }

    double electron_temperature(const State& state) const {
        const double& w = state[0];
        const double& v = state[2];
        const double& pe = state[3];

        const double mdot = 1./geometry(w).area_scale;

        const double n_e = (mdot/v)*pars.e_per_gram*units.mass;
        return erg_to_kev*units.energy*pe/n_e;
    }
};

static_assert(AccretionEquation<TwoTempAnyGeoAccretion<geometry::DipoleGeometry>>);

}
