#include <array>

#include "spdlog/spdlog.h"

#include "cataclysmic_variable.hh"
#include "constants.hh"
#include "geometry/dipole.hh"
#include "integration.hh"
#include "rk45.hh"
#include "root_finding.hh"
#include "shock_height.hh"
#include "solar_abundance.hh"
#include "status.hh"

int main(){
    spdlog::set_level(spdlog::level::debug);
    using namespace mcvspec;
    using abundance::reference_composition;
    WhiteDwarf am_her = WhiteDwarf(0.62*m_sol, 185.6550283*60, 13.6e6);
    AccretionColumn<geometry::DipoleGeometry> col = AccretionColumn{
        .accretion_rate=1.27*1e15,
        .footprint_area=1e15,
        .metallicity=1,
        .geometry = geometry::DipoleGeometry(0.325)
    };
    MagneticCataclysmicVariable<geometry::DipoleGeometry> mCV(am_her, col);
    TwoTempAnyGeoAccretion ode(mCV, reference_composition<abundance::lodders>);

    std::array<double,4> y;
    double s_s = ode.shock_boundary(0.8, y);

    integration::rk45::RK45 integrate(
        ode,
        s_s,
        0,
        y,
        mcvspec::integration::Options{.rtol=1e-8, .atol=1e-10}
    );

    Result wf = find_landing_coordinate(ode, integrate, 0.8);
    const double r_shock = (mCV.column.geometry.radial_coordinate(0.8)-1)*ode.units.length;
    const double r_base = (mCV.column.geometry.radial_coordinate(wf.payload)-1)*ode.units.length;
    spdlog::info("A column starting at {} cm cools at {} cm", r_shock, r_base);

    Result res = bracket_shock_position(ode, integrate, mcvspec::root_finding::Options{.tol=1e-6, .max_iter=1000000});
    spdlog::info("Bracket terminated with status {}", static_cast<int>(res.status));
    if(res.success()){
        spdlog::info("Shock height is between {} and {}", res.payload.lower, res.payload.upper);
    }

    double h_s = find_shock_height(ode, integrate, res.payload, mcvspec::root_finding::Options{.tol=1e-6, .max_iter=1000000}).payload;
    spdlog::info("Shock height is {}", h_s);

    return 0;
}
