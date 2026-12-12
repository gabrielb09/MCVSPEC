#include <filesystem>

#include <CCfits/CCfits>

#include "bremsstrahlung.hh"

namespace mcvspec{ namespace spectrum{

AtomDB::AtomDB(const std::filesystem::path& path) {
    CCfits::FITS file(
        path.string(),
        CCfits::Read,
        std::string{"PARAMETERS"},
        false
    );

    auto& parameters = file.extension("PARAMETERS");

    parameters.column("kT").read(temperature, 1, parameters.rows());
}

}}
