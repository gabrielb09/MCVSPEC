#pragma once

#include <type_traits>
#include <concepts>

#include <spdlog/fmt/fmt.h>
#include <magic_enum/magic_enum.hpp>

namespace mcvspec{

template <typename T>
concept Status = std::is_enum_v<T> && requires {
    requires T::success == static_cast<T>(0);
    requires T::failure == static_cast<T>(1);
};

template <typename T, Status S>
struct Result {
    using PayloadType = T;
    using StatusType = S;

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

template<mcvspec::Status S>
struct fmt::formatter<S> : fmt::formatter<fmt::string_view> {

    auto format(S status, fmt::format_context& ctx) const {
        return fmt::formatter<fmt::string_view>::format(
            magic_enum::enum_name(status), ctx
        );
    }
};
