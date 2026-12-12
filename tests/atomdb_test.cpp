#include <filesystem>

#include "spdlog/spdlog.h"

#include "bremsstrahlung.hh"

int main(int argc, char* argv[]){
    spdlog::set_level(spdlog::level::debug);
    auto fpath = std::filesystem::path(argv[1]);

    auto apec = mcvspec::spectrum::AtomDB(fpath);

    for(auto kT : apec.temperatures()){
        spdlog::info("{}", kT);
    }


}
