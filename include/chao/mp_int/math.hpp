#pragma once
#include <tuple>
#include "mp_int.hpp"

namespace chao{

template<detail::derived_expression E>
constexpr auto abs(E&& e) noexcept
-> mp_int<
    detail::sign_v<std::remove_cvref_t<E>>,
    detail::bit_length_v<std::remove_cvref_t<E>>
>
{
    return expr_to_mp_int(e < 0 ? -e : e);
}

template<detail::derived_expression E, detail::expression F>
constexpr auto power(const E& base, F exp) noexcept
-> mp_int<
    detail::sign_v<std::remove_cvref_t<E>>,
    detail::bit_length_v<std::remove_cvref_t<E>>
>
{
    decltype(auto) n = expr_to_mp_int(base);
    decltype(auto) expv = expr_to_entity(exp);
    mp_int<
        detail::sign_v<std::remove_cvref_t<E>>,
        detail::bit_length_v<std::remove_cvref_t<E>>
    > ret = 1;
    while(expv) {
        if(expr_to_mp_int(expv & 1)) ret *= n;
        n *= n;
        expv >>= 1;
    }
    return ret;
}

template<class T, detail::expression E>
constexpr auto bi_pow(T base, E&& exp) noexcept
-> std::remove_cvref_t<T>
{
    decltype(auto) expv = expr_to_entity(exp);
    std::remove_cvref_t<T> ret(1);
    while(expv) {
        if(expr_to_entity(expv & 1)) ret *= base;
        base *= base;
        expv >>= 1;
    }
    return ret;
}

template<class T, detail::expression E>
constexpr auto bi_pow(T base, E&& exp, const T& mod) noexcept
-> std::remove_cvref_t<T>
{
    decltype(auto) expv = expr_to_entity(exp);
    std::remove_cvref_t<T> ret(1);
    while(expv) {
        if(expr_to_entity(expv & 1)) {
            ret *= base;
            ret %= mod;
        }
        base *= base;
        base %= mod;
        expv >>= 1;
    }
    return ret;
}


/// <summary>
/// 拡張ユークリッド互除法 
/// bに素数を指定し、有限体Z/bZ上でaの逆元を求める。
/// </summary>
/// <returns>d = ax + byとなるような{d, x, y}</returns>
template<class Int>
constexpr auto ex_gcd(const Int& a, const Int& b)
-> std::tuple<Int, Int, Int>
{
    if (b == 0) return std::make_tuple((Int)a, (Int)1, (Int)0);
    auto [d, y, x] = ex_gcd<Int>(b, a % b);
    y -= a / b * x;
    return std::make_tuple(d, x, y);
}

/**
 * @brief 最大公約数を求める
 * @return 最大公約数
 */
template<class T>
constexpr T gcd(const T& a, const T& b) noexcept {
    auto [d, y, x] = ex_gcd(a, b);
    return d;
}

template<class T>
constexpr T lcm(const T& a, const T& b) noexcept {
    return a / gcd(a, b) * b;
}

template<class Int>
constexpr Int mod_abs(const Int& a, const Int m) noexcept {
    return a < 0 ? (Int)(a % m + m) : (Int)(a % m);
}
}
