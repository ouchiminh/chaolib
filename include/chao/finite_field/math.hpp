#pragma once
#include "finite_field.hpp"
#include "operators.hpp"

namespace chao {

template<detail::ff_expr E>
constexpr auto frobenius(const E& expr)
-> typename E::field_type
{
    decltype(auto) entity = expr.evaluate();
    if (entity.is_on_prime_field()) return entity;
    return bi_pow(entity, E::characteristic);
}

template<detail::ff_expr E>
constexpr bool is_square(const E& square) noexcept {
    using field_type = typename std::remove_cvref_t<E>::field_type;
    return field_type::identity() == bi_pow(square.evaluate(), (field_type::order - 1) / 2);
}

template<detail::ff_expr E>
constexpr auto find_non_square() noexcept {
    using field_type = typename std::remove_cvref_t<E>::field_type;
    using int_type = typename field_type::int_type;
    using underlying_type = typename field_type::underlying_type;
    using ord_type = decltype(field_type::order);
    // https://sehermitage.web.fc2.com/cmath/cmath_11.html
    field_type result;
    for(ord_type i = 2; i < field_type::order; ++i) {
        // 原始元にxmulしていく
    }
}

template<detail::ff_expr E>
constexpr auto sqrt(const E& square) noexcept
-> typename std::remove_cvref_t<E>::field_type
{
    decltype(auto) n = square.evaluate();
}

}