#pragma once
#include <type_traits>
#include <utility>

#include "expression.hpp"
#include "../group.hpp"

namespace chao{

#ifdef FF_TMPEXPR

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

template<detail::expression F, detail::ff_expr E>
constexpr auto operator *(E&& e, F&& f) noexcept
-> detail::ff_scalar_mul_expr<std::remove_cvref_t<F>, std::remove_cvref_t<E>>
{
    return {std::forward<F>(f), std::forward<E>(e)};
}

#else

#define DEF_FF_OPERATOR(op) \
template<detail::ff_expr E, detail::ff_expr F>\
constexpr auto operator op(E e, F&& f) noexcept\
-> typename std::remove_cvref_t<E>::field_type\
{\
    return e op ## = f;\
}

DEF_FF_OPERATOR(+)
DEF_FF_OPERATOR(-)
DEF_FF_OPERATOR(*)
DEF_FF_OPERATOR(/)

#undef DEF_FF_OPERATOR

template<detail::expression E, detail::ff_expr F>
constexpr auto operator *(E&& e, F f) noexcept
-> typename std::remove_cvref_t<F>::field_type
{
    return f *= e;
}
template<detail::expression E, detail::ff_expr F>
constexpr auto operator *(F f, E&& e) noexcept
-> typename std::remove_cvref_t<F>::field_type
{
    return f *= e;
}

#endif

template<detail::ff_expr F>
constexpr auto operator*(F f, const typename F::underlying_type& s) noexcept {
    return f *= s;
}
template<detail::ff_expr F>
constexpr auto operator*(const typename F::underlying_type& s, F f) noexcept {
    return f *= s;
}

template<detail::ff_expr E>
constexpr auto operator +(E&& e, typename std::remove_cvref_t<E>::field_type::int_type i) noexcept
-> typename std::remove_cvref_t<E>::field_type
{
    return e + typename std::remove_cvref_t<E>::field_type(i);

}
template<detail::ff_expr E>
constexpr auto operator +(typename std::remove_cvref_t<E>::field_type::int_type i, E&& e) noexcept
-> typename std::remove_cvref_t<E>::field_type
{
    return e + typename std::remove_cvref_t<E>::field_type(i);
}
template<detail::ff_expr F, detail::expression I>
constexpr auto operator^(F f, I&& i) noexcept
{
    return f ^= i;
}

template<detail::ff_expr F>
constexpr auto operator+(F&& f, group::zero_type) noexcept {
    return std::forward<F>(f);
}
template<detail::ff_expr F>
constexpr auto operator+(group::zero_type, F&& f) noexcept {
    return std::forward<F>(f);
}

template<detail::ff_expr F>
constexpr auto operator*(F&& f, group::id_type) noexcept {
    return std::forward<F>(f);
}
template<detail::ff_expr F>
constexpr auto operator*(group::id_type, F&& f) noexcept {
    return std::forward<F>(f);
}
} // namespace chao
