#pragma once
#include "polynomial.hpp"
namespace chao {

struct power{
    template<class T, class Int>
    static constexpr T binomial_coef(Int n, Int k) {
        k = std::min(k, n-k);
        if (k == 0) return T(1);
        if (k == 1) return T(n);
        if (k > n) return T(0);

        Int ret = 1;
        for (Int i = 1; i <= k; ++i) {
            ret = ret * (n + 1 - i) / i;
        }
        return T(ret);
    }

    template<class T, class U>
    static constexpr ::chao::polynomial<T, U> poly_power_impl(const ::chao::polynomial<T, U>& a, typename ::chao::polynomial<T, U>::index_type e) {
        // 単項式
        typedef typename ::chao::polynomial<T, U>::index_type index_type;
        ::chao::polynomial<T, U> ret = ::chao::polynomial<T, U>::constant(0);
        if (a.get_poly().next_index(a.get_poly().next_index()) > a.degree()) {
            auto d = a.degree();
            ret.get_poly().resize(d * e + 1);
            ret.get_poly().assign_at(d * e, bi_pow(a[d], e));
            return ret;
        }
        // f1 = lower
        // f2 = higher
        
        index_type half = (a.degree() + 1) / 2;
        ::chao::polynomial<T, U> f1(a.get_poly().range(0, half)), f2(a.get_poly().range(half, a.degree() + 1));
        auto shift_poly = [](const ::chao::polynomial<T, U>& f, index_type width) {
            ::chao::polynomial<T, U> r = ::chao::polynomial<T, U>::constant(0);
            r.get_poly().resize(f.degree() + width + 1);
            for (index_type i = 0; i <= f.degree(); ++i) {
                r.get_poly().assign_at(i + width, f[i]);
            }
            r.get_poly().finalize();
            return r;
        };
        ret += poly_power_impl(f1, e);
        ret += shift_poly(poly_power_impl(f2, e), half*2);

        f2 = shift_poly(f2, half);
        auto till = expr_to_entity((e + 1) / 2);
        for(index_type i = 1; i < till; ++i) {
            auto bc = binomial_coef<T>(e, i);
            ret += bc * poly_power_impl(f1, e - i) * (poly_power_impl(f2, i));
            ret += bc * poly_power_impl(f1, i) * (poly_power_impl(f2, e - i));
        }
        if (!expr_to_entity(e & 1)) {
            ret += binomial_coef<T>(e, till) * poly_power_impl(f1, till) * (poly_power_impl(f2, till));
        }
        return ret;
    }

    template<class T, class U>
    static constexpr void poly_power(::chao::polynomial<T, U>& out, const ::chao::polynomial<T, U>& a, typename ::chao::polynomial<T, U>::index_type e) {
        typedef typename ::chao::polynomial<T, U>::index_type index_type;
        if (e == index_type(0)) {
            out = ::chao::polynomial<T, U>(T(1));
            return;
        } else if (e == index_type(1)) {
            out = a;
            return;
        }
        out = std::move(poly_power_impl(a, e));
    }

};
}