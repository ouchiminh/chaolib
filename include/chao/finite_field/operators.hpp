#pragma once
#include <type_traits>
#include <utility>

#include "expression.hpp"

namespace chao{

#define DEF_FF_OPERATOR(op, expr_name) \
template<detail::ff_expr E, detail::ff_expr F>\
constexpr auto operator op(E&& e, F&& f) noexcept\
-> detail::expr_name<std::remove_cvref_t<E>, std::remove_cvref_t<F>>\
{\
    return {std::forward<E>(e), std::forward<F>(f)};\
}

DEF_FF_OPERATOR(+, ff_add_expr)
DEF_FF_OPERATOR(-, ff_sub_expr)
DEF_FF_OPERATOR(*, ff_mul_expr)
DEF_FF_OPERATOR(/, ff_div_expr)

#undef DEF_FF_OPERATOR

template<detail::expression E, detail::ff_expr F>
constexpr auto operator *(E&& e, F&& f) noexcept
-> detail::ff_scalar_mul_expr<std::remove_cvref_t<E>, std::remove_cvref_t<F>>
{
    return {std::forward<E>(e), std::forward<F>(f)};
}

}
