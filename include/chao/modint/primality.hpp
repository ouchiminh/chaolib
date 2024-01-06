#pragma once
#include <cstddef>
#include <iterator>
#include <list>
#include <map>
#include <random>
#include <ranges>
#include <type_traits>
#include <tuple>
#include <utility>

#include "../mp_int.hpp"
#include "modulus.hpp"

namespace chao {

template<detail::expression T>
[[nodiscard]]
auto mod_mul(const T& a, const T& b, const T& m)
-> std::decay_t<decltype(expr_to_entity(std::declval<T>()))>
{
    return (a * b) % m;
}

template<detail::expression T>
[[deprecated]]
[[nodiscard]]
auto mod_pow(T base, const T& e, const T& m)
-> std::decay_t<decltype(expr_to_entity(std::declval<T>()))>
{
    decltype(auto) expv = expr_to_entity(e);
    std::remove_cvref_t<T> ret = 1;
    while(expv) {
        if(expr_to_entity(expv & 1)) {
            ret *= base;
            ret %= m;
        }
        base *= base;
        base %= m;
        expv = expv >> 1;
    }
    return ret;
}

template<class Int, class Rnd = random_int_generator<std::mt19937_64, std::decay_t<decltype(expr_to_entity(std::declval<Int>()))>>>
[[nodiscard]]
bool is_prime_number(Int&& value, Rnd random = Rnd{}, int k = sizeof(Int) * 8) noexcept {
    using int_type = std::decay_t<decltype(expr_to_entity(std::declval<Int>()))>;
    int_type d;
    decltype(auto) n = expr_to_entity(value);
    n = n < 0 ? -n : n;
    if(n == 2) return true;
    if(n == 1 || expr_to_entity(n & 1) == 0) return false;
    d = n - 1;
    while(expr_to_entity(d & 1) == 0) d >>= 1;
    for(int i = 0; i < k; ++i){
        int_type a = random() % (n-2) + 1;
        int_type t = d;
        int_type y = bi_pow(a, t, n);
        while((t != (n - 1)) && (y != 1) && (y != n - 1)){
            y = mod_mul(y, y, n);
            t <<= 1;
        }
        if((y != expr_to_entity(n - 1)) && (expr_to_entity(t & 1) == 0)) return false;
    }
    return true;
}

template<detail::expression Int>
[[nodiscard]]
auto find_factor(Int&& n) {
    using int_type = std::decay_t<decltype(expr_to_entity(std::declval<Int>()))>;
    constexpr auto bit_length = detail::bit_length_v<int_type>;
    constexpr int_type loop = (int_type)1 << (bit_length / 3 + 1);
    decltype(auto) value = expr_to_entity(n);
    auto f = [&value](const int_type& x) -> int_type {return (x * x + 1) % value;};
    if (expr_to_entity(value & 1) == 0) return (int_type)2;

    int_type x = std::random_device{}(), y = x;

    for (int_type i = 0; i < loop; ++i) {
        using std::abs;
        x = f(x);
        y = f(f(y));
        
        if (auto d = gcd(abs(x - y), value); 1 < d && d < value) return d;
    }
    return (int_type)1;
}

/**
 * @brief 素因数分解
 * @details Pollardのロー法によって整数nの素因数分解を行う．計算量はO(sqrt(n))
 * @return 素因数分解の結果を格納する
 * 戻り値の各要素は(素因数, 指数)のペアである．
 */
template<detail::expression Int>
[[nodiscard]]
auto factorize(Int&& n)
-> std::map<std::decay_t<decltype(expr_to_entity(std::declval<Int>()))>, int>
{
    using int_type = std::decay_t<decltype(expr_to_entity(std::declval<Int>()))>;
    decltype(auto) value = expr_to_entity(n);
    std::map<int_type, int> ret{};
    if (value == 1 || value == 0) return ret;

    while (is_prime_number(value) == false) {
        auto d = find_factor(value);
        if (d == 1 || d == value) continue;
        value /= d;
        if (is_prime_number(d)) {
            ret[d] += 1;
        } else {
            auto&& tmp = factorize(d);
            for (auto& [p, e] : tmp) {
                ret[p] += e;
            }
        }
    }
    ret[value] += 1;
    return ret;
}

namespace detail{

template<class Itr>
requires detail::derived_mod_expr<typename std::iterator_traits<Itr>::value_type>
[[nodiscard]]
auto crt(Itr begin, Itr end)
-> std::iterator_traits<Itr>::value_type
{
    using modint = std::iterator_traits<Itr>::value_type;
    std::size_t s = std::distance(begin, end);
    switch (s) {
    case 0:
        assert(false);
    case 1:
        return *begin;
    case 2: 
    {
        modint a = *begin;
        modint b = *(++begin);
        auto [x, m] = ::chao::crt<typename modint::int_type>(a.get(), a.mod.get_modulus(), b.get(), b.mod.get_modulus()); 
        return modint{x, std::in_place, m};
    }
    default: 
    {
        modint x1 = crt(begin, std::next(begin, s / 2));
        modint x2 = crt(std::next(begin, s / 2), end);
        auto [x, m] = ::chao::crt(x1.get(), x1.mod.get_modulus(), x2.get(), x2.mod.get_modulus());
        return modint{x, std::in_place, m};
    }
    }
}

} // namespace detail

/**
 * @brief Chinese Remainder Theorem
 * 
 * This function is implementation of Generalized Chinese Remainder Theorem.
 * @tparam ModIntRange range of modints
 * @param mods {a_i mod m_i}
 * @return x mod Π m_i s.t. x = a_i mod m_i
 */
template<std::ranges::sized_range ModIntRange>
requires detail::derived_mod_expr<std::ranges::range_value_t<ModIntRange>>
[[nodiscard]]
auto crt(ModIntRange&& mods)
-> std::decay_t<std::ranges::range_value_t<ModIntRange>>
{
    using std::ranges::size, std::ranges::begin, std::ranges::end;
    return detail::crt(begin(mods), end(mods));
}

}
