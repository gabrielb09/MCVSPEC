#pragma once

#include <filesystem>
#include <string>
#include <vector>

namespace mcvspec{ namespace spectrum{

class AtomDB {
private:
    std::vector<double> temperature;

public:
    explicit AtomDB(const std::filesystem::path& path);

    std::vector<double> temperatures() const noexcept {
        return temperature;
    }

    std::size_t size() const noexcept {
        return temperature.size();
    }
};

}}
