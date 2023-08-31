#pragma once
#include <random>
#include <type_traits>

#include "../mp_int.hpp"
#include "modulus.hpp"

namespace chao {

template<detail::expression T>
auto mod_mul(const T& a, const T& b, const T& m)
-> std::decay_t<decltype(expr_to_entity(std::declval<T>()))>
{
    return (a * b) % m;
}
template<detail::expression T>
[[deprecated]]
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

template<class Int, class Rnd = random_int_generator<std::mt19937_64, Int>>
bool is_prime_number(Int&& n, Rnd random = Rnd{}, int k = sizeof(Int) * 8) noexcept {
    using int_type = std::remove_cvref_t<Int>;
    int_type d;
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

}
