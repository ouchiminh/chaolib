#pragma once
#include <bit>
#include <cstdint>
#include "mp_int.hpp"

namespace chao {

template<detail::derived_expression E>
[[nodiscard]]
constexpr unsigned int countr_zero(const E& expr) {
    decltype(auto) value = expr_to_entity(expr);
    for(auto i = 0u; i < value.value_.length; ++i) {
        if (value.value_.poly[i]) 
            return std::countr_zero(value.value_.poly[i]) + i * sizeof(typename std::decay_t<E>::coeff_type) * 8;
    }
    return value.value_.bit_length;
}

template<detail::derived_expression E>
[[nodiscard]]
constexpr unsigned int countl_zero(const E& expr) {
    decltype(auto) value = expr_to_entity(expr);
    for(int i = value.value_.length - 1; i >= 0; --i) {
        if (value.value_.poly[i]) 
            return std::countl_zero(value.value_.poly[i]) + (value.value_.length - i - 1) * sizeof(typename std::decay_t<E>::coeff_type) * 8;
    }
    return value.value_.bit_length;
}

template<detail::expression E>
constexpr unsigned int popcount(const E& expr) {
    constexpr std::uint8_t dictionary[256] ={
        0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4,
        1, 2, 2, 3, 2, 3, 3, 4, 2, 3, 3, 4, 3, 4, 4, 5,
        1, 2, 2, 3, 2, 3, 3, 4, 2, 3, 3, 4, 3, 4, 4, 5,
        2, 3, 3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6,
        1, 2, 2, 3, 2, 3, 3, 4, 2, 3, 3, 4, 3, 4, 4, 5,
        2, 3, 3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6,
        2, 3, 3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6,
        3, 4, 4, 5, 4, 5, 5, 6, 4, 5, 5, 6, 5, 6, 6, 7,
        1, 2, 2, 3, 2, 3, 3, 4, 2, 3, 3, 4, 3, 4, 4, 5,
        2, 3, 3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6,
        2, 3, 3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6,
        3, 4, 4, 5, 4, 5, 5, 6, 4, 5, 5, 6, 5, 6, 6, 7,
        2, 3, 3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6,
        3, 4, 4, 5, 4, 5, 5, 6, 4, 5, 5, 6, 5, 6, 6, 7,
        3, 4, 4, 5, 4, 5, 5, 6, 4, 5, 5, 6, 5, 6, 6, 7,
        4, 5, 5, 6, 5, 6, 6, 7, 5, 6, 6, 7, 6, 7, 7, 8
    };
    decltype(auto) value = expr_to_entity(expr);
    unsigned int cnt = 0;
    for(auto i = 0u; i < sizeof(value); ++i) {
        cnt += dictionary[(std::uint8_t)value];
        value >>= 8;
    }
    return cnt;
}

}
