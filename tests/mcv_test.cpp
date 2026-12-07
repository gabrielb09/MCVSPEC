#include <iostream>
#include <array>

#include "Cataclysmic_Variable.hh"
#include "constants.hh"
#include "geometry/dipole.hh"
#include "integration.hh"
#include "rk45.hh"
#include "solar_abundance.hh"

int main(){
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
    AccretionEquation ode(mCV, reference_composition<abundance::lodders>);

    std::cout << ode.coeffs.bremsstrahlung << ", " << ode.coeffs.cyclotron << ", " << ode.coeffs.exchange << std::endl;

    std::array<double,4> y;
    double s_s = ode.shock_boundary(0.8, y);

    integration::rk45::RK45 integrate(
        ode,
        s_s,
        0,
        y,
        mcvspec::integration::Options{.rtol=1e-8, .atol=1e-10}
    );
    while(integrate.step()==integration::Status::success){
        std::cout << integrate.coordinate() << ", " << integrate.dydt()[0] << ", " << integrate.dydt()[1] << ", " << integrate.dydt()[2] << ", " << integrate.dydt()[3] <<std::endl;
    }

    return 0;
}
