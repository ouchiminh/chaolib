#pragma once
#include "mp_int.hpp"

namespace chao {

template<detail::derived_expression E>
constexpr unsigned int countr_zero(const E& expr) {
    decltype(auto) value = expr_to_entity(expr);
    std::decay_t<decltype(value)> mask = 1;
    constexpr unsigned int blen = detail::bit_length_v<decltype(mask)>;

    for(unsigned int i = 0; i < blen; ++i) {
        if(expr_to_entity(value & mask) > 0) return i;
        mask <<= 1;
    }
    return blen;
}

}
