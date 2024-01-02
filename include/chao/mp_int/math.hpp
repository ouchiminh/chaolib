#pragma once
#include <cassert>
#include <tuple>
#include <utility>
#include "mp_int.hpp"

namespace chao{

template<detail::derived_expression E>
constexpr auto abs(E&& e) noexcept
-> mp_int<
    detail::sign_v<std::remove_cvref_t<E>>,
    detail::bit_length_v<std::remove_cvref_t<E>>
>
{
    decltype(auto) n = expr_to_mp_int(e);
    return expr_to_mp_int(n < 0 ? -n : n);
}

template<detail::derived_expression E, detail::expression F>
[[deprecated]]
[[nodiscard]]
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
[[nodiscard]]
constexpr auto bi_pow(T base, E&& exp) noexcept
-> std::remove_cvref_t<T>
{
    decltype(auto) expv = expr_to_entity(exp);
    assert(expv >= 0);
    std::remove_cvref_t<T> ret(1);
    while(expv) {
        if(expr_to_entity(expv & 1)) ret *= base;
        base *= base;
        expv >>= 1;
    }
    return ret;
}

template<class T, detail::expression E>
[[nodiscard]]
constexpr auto bi_pow(T base, E&& exp, const T& mod) noexcept
-> std::remove_cvref_t<T>
{
    decltype(auto) expv = expr_to_entity(exp);
    assert(expv >= 0);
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

namespace detail {

template<class T>
concept divisible = requires(T a, T b) {
    a.div(b);
};

/** @brief
 * 拡張ユークリッド互除法 
 * bに素数を指定し、有限体Z/bZ上でaの逆元を求める。
 * @return d = ax + byとなるような{d, x, y}</returns>
 */ 
template<class Int>
constexpr auto ex_gcd(const Int& a, const Int& b)
-> std::tuple<Int, Int, Int>
{
    if (b == 0) return std::make_tuple((Int)a, (Int)1, (Int)0);
    if constexpr(divisible<Int>) {
        auto cp = a;
        std::pair<Int&, Int> r = cp.div(b);

        auto [d, y, x] = ex_gcd<Int>(b, r.second);
        y -= r.first * x;
        return std::make_tuple(std::move(d), std::move(x), std::move(y));
    } else {
        auto [d, y, x] = ex_gcd<Int>(b, a % b);
        y -= a / b * x;
        return std::make_tuple(std::move(d), std::move(x), std::move(y));
    }
}

template<size_t N, size_t ...I>
consteval auto make_index_range_impl(std::index_sequence<I...>) noexcept
-> std::index_sequence<N + I...>
{ return {}; }

template<size_t F, size_t L>
using make_index_range = decltype(make_index_range_impl<F>(std::make_index_sequence<L - F>{}));

template<size_t ...I, class ...Args>
constexpr auto extract_tuple(std::index_sequence<I...>, std::tuple<Args...>& args) noexcept {
    return
        std::forward_as_tuple(
            std::forward<
                std::tuple_element_t<
                    I, std::tuple<Args...>
                >
            >(std::get<I>(args))...
        );
}

template<class ...Args>
constexpr auto ex_gcd_impl(std::tuple<Args...> args) noexcept
-> std::tuple<std::tuple_element_t<0, std::tuple<std::decay_t<Args>...>>, std::decay_t<Args>...>
{
    if constexpr (sizeof...(Args) == 1) {
        using type = std::decay_t<std::tuple_element_t<0, std::tuple<Args...>>>;
        return std::make_tuple(std::get<0>(std::move(args)), type(1));
    } else if constexpr (sizeof...(Args) == 2) {
        return ::chao::detail::ex_gcd(std::get<0>(args), std::get<1>(args));
    } else {
        auto rf = ex_gcd_impl(extract_tuple(make_index_range<0, sizeof...(Args) / 2>{}, args));
        auto rl = ex_gcd_impl(extract_tuple(make_index_range<sizeof...(Args) / 2, sizeof...(Args)>{}, args));
        auto [d, x, y] = ::chao::detail::ex_gcd(std::get<0>(rf), std::get<0>(rl));
        auto f = []<class T, size_t ...I, class ...Args2>(std::index_sequence<I...>, T&& x, std::tuple<Args2...>& args){
            return std::make_tuple(std::get<I>(args) * x...);
        };
        return std::tuple_cat(
            std::make_tuple(std::move(d)),
            f(make_index_range<1, std::tuple_size_v<decltype(rf)>>{}, x, rf),
            f(make_index_range<1, std::tuple_size_v<decltype(rl)>>{}, y, rl)
        );
    }
}

} // namespace detail

/**
 * @brief 拡張ユークリッド互除法
 * @return {d, x1, x2, ..., xn} where d = gcd(a1, ..., an) and a1 * x1 + ... + an * xn = d
 */
template<class ...Args>
constexpr auto ex_gcd(Args&& ...args) noexcept
{
    return detail::ex_gcd_impl(std::forward_as_tuple(std::forward<Args>(args)...));
}

/**
 * @brief 
 * 法`m`の下で絶対値を求める．
 * @tparam Int 整数型
 * @param a 絶対値を取りたい値
 * @param m 法
 * @return Int 法`m`の下での`a`の絶対値
 */
template<class Int>
constexpr Int mod_abs(const Int& a, const Int m) noexcept {
    return a < 0 ? (Int)(a % m + m) : (Int)(a % m);
}

/**
 * @brief 最大公約数を求める
 * @return 最大公約数
 */
template<class T>
constexpr T gcd(const T& a, const T& b) noexcept {
    return std::get<0>(ex_gcd(a, b));
}

/**
 * @brief 
 * 最小公倍数を求める
 * @param a 整数
 * @param b 整数
 * @return T 最小公倍数
 */
template<class T>
constexpr T lcm(const T& a, const T& b) noexcept {
    return a / gcd(a, b) * b;
}

/**
 * @brief 
 * 中国剰余定理
 * @param a1 1つ目の剰余
 * @param m1 1つ目の法
 * @param a2 2つ目の剰余
 * @param m2 2つ目の法
 * @return std::pair<T, T> {x, m} where x = a1 (mod m1), x = a2 (mod m2)
 */
template<detail::expression S, detail::expression T, detail::expression U, detail::expression V>
constexpr auto crt(const S& a1, const T& m1, const U& a2, const V& m2) noexcept {
    using int_type = std::decay_t<decltype(std::declval<S>())>;
    auto [d, x, y] = ex_gcd(expr_to_entity(m1), expr_to_entity(m2));
    if (expr_to_entity((a1 - a2) % d) != 0) return std::make_pair((int_type)0, (int_type)0);
    int_type m = expr_to_entity(m1 / d * m2);
    int_type ret = expr_to_entity(a1 + (a2 - a1) / d * x * m1);
    return std::make_pair(mod_abs(ret, m), m);
}

}
