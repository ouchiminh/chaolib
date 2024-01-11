#pragma once
#include <bit>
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
    constexpr auto exp = expr_to_entity((field_type::order - 1) / 2);
    return field_type::identity() == bi_pow(square.evaluate(), exp) && square != field_type::zero();
}

template<detail::ff_expr E>
constexpr auto find_non_square() noexcept
-> typename E::field_type
{
    using field_type = typename std::remove_cvref_t<E>::field_type;
    using int_type = typename field_type::int_type;
    using ord_type = std::remove_cv_t<decltype(field_type::order)>;
    // https://sehermitage.web.fc2.com/cmath/cmath_11.html
    const field_type primitive = field_type::primitive_element();
    field_type result = field_type::random();
    for(ord_type i = 0; i < field_type::order; ++i) {
        // 原始元をべき乗していく
        if(!is_square(result)) break;
        result = field_type::random();
    }
    return result;
}

template<detail::ff_expr E>
constexpr auto sqrt(const E& square) noexcept
-> typename std::remove_cvref_t<E>::field_type
{
    using field = typename E::field_type;
    using std::countr_zero;
    decltype(auto) x = square.evaluate();
    assert(is_square(x));
    constexpr unsigned int s = countr_zero(field::order - 1);
    constexpr typename field::order_type t = expr_to_entity((field::order - 1) >> s);
    field b = find_non_square<field>();
    field c = bi_pow(b, t);
    field inv = x.inv();
    field r = bi_pow(x, (t + 1) >> 1);
    for(unsigned i = 1; i < s; ++i) {
        field d = bi_pow((r * r * inv).evaluate(),
                         bi_pow(typename E::order_type(2), s - i - 1));
        if (d != field::identity()) {
            r = r * c;
        }
        c *= c;
    }
    return r;
}

}