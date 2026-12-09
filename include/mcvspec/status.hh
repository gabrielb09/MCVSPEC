#pragma once

#include <type_traits>

namespace mcvspec{

template <typename T>
concept Status = std::is_enum_v<T> && requires {
    requires T::success == static_cast<T>(0);
};

template <typename T, Status S>
struct Result {
    T payload;
    S status;

    constexpr bool success() const noexcept {
        return status == S::success;
    }

    constexpr explicit operator bool() const noexcept {
        return success();
    }
};

}
