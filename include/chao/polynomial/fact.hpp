#pragma once

#include <cstddef>
#include <cstdint>
#include <list>

#include "polynomial.hpp"
#include "../finite_field.hpp"
#include "../mp_int/math.hpp"
#include "../../Eigen/Core"
#include "../../Eigen/Dense"

namespace chao {

template<detail::ff_expr T, class U>
auto square_free(::chao::polynomial<T, U> f)
-> std::list<std::pair<::chao::polynomial<typename T::field_type, U>, int>>
{
    using field_type = typename T::field_type;
    ::chao::polynomial<field_type, U> F(field_type::identity());
    std::list<std::pair<::chao::polynomial<field_type, U>, int>> ret;
    if (f.degree() == 0) {
        ret.emplace_back(f, 1);
        return ret;
    }
    if (auto fd = f.diff(); fd != field_type::zero()) {
        auto flat = f / gcd(f, fd);
        U m = 0;
        while(flat.degree() > 0) {
            while(f % flat == field_type::zero()) {
                f /= flat;
                ++m;
            }
            auto flat1 = gcd(flat, f);
            auto g = flat / flat1;
            flat = flat1;
            F = F * bi_pow(g, m);
            if(g != field_type::identity()) ret.emplace_back(g, m);
        }
    }
    if (f.degree() > 0) {
        constexpr auto p = field_type::characteristic;
        constexpr auto exp = expr_to_entity(field_type::order / p);
        ::chao::polynomial<T, U> g = field_type::zero();
        for(U i = 0; i <= f.degree(); i += p) {
            g += bi_pow(f.get_poly()[i], exp) * (::chao::polynomial<field_type, U>::variable() ^ expr_to_entity(i / p));
        }
        ret.splice(ret.end(), square_free(g));
        for(auto&[_, m] : ret) m *= p;
    }
    return ret;
}

template<detail::ff_expr T, class U>
std::list<std::pair<::chao::polynomial<T, U>, int>> factorize(const ::chao::polynomial<T, U>& f) {
    using field_type = typename T::field_type;
    using int_type = std::decay_t<decltype(field_type::order)>;
    std::list<std::pair<::chao::polynomial<T, U>, int>> factors;
    if (f.degree() <= 1) {
        factors.emplace_back(f, 1);
        return factors;
    }
    factors = square_free(f);

    // sqf : square free factor
    // output : factorization of sqf
    auto berlekamp = [&](const ::chao::polynomial<T, U>& sqf)
    -> std::list<std::pair<::chao::polynomial<T, U>, int>>
    {
        std::list<std::pair<::chao::polynomial<T, U>, int>> F;
        F.emplace_back(sqf, 1);
        // Construct Petr-Berlekamp Matrix
        Eigen::MatrixX<field_type> pbm;
        pbm.resize(sqf.degree(), sqf.degree());
        for(int i = 0; i < sqf.degree(); ++i) {
            polynomial<field_type, int_type> rem = f.variable() ^ (i * field_type::order);
            for(int j = 0; j < sqf.degree(); ++j) {
                if (j > rem.degree()) pbm(i, j) = field_type::zero();
                else pbm(i, j) = rem.get_poly()[j];
            }
        }
        // auto k = Eigen::Kernel(pbm - Eigen::MatrixX<field_type>::Identity(sqf.degree(), sqf.degree()));
    };
}

} // namespace chao
