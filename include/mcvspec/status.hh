#pragma once

#include <type_traits>

namespace mcvspec{

template <typename T>
concept Status = std::is_enum_v<T> && requires {
    requires T::success == static_cast<T>(0);
    requires T::failure == static_cast<T>(1);
};

template <typename T, Status S>
struct Result {
    T payload;
    S status;

    constexpr bool success() const noexcept {
        return status == S::success;
    }

    constexpr operator T&() & noexcept {
        return payload;
    }

    constexpr operator const T&() const & noexcept {
        return payload;
    }
};

enum class GenericStatus{
    success=0,
    failure=1,
};

}
