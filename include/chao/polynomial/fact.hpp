#pragma once

#include <cstddef>
#include <cstdint>
#include <list>

#include "polynomial.hpp"
#include "../finite_field.hpp"
#include "../mp_int/math.hpp"
#include "../../Eigen/Core"
#include "../../Eigen/Dense"
#include "../../Eigen/LU"

#include "detail/calc.hpp"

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

template<detail::ff_expr T, std::integral U>
std::list<std::pair<::chao::polynomial<T, U>, int>> factorize(const ::chao::polynomial<T, U>& f) {
    using field_type = typename T::field_type;
    using polynomial_type = ::chao::polynomial<field_type, U>;

    std::list<std::pair<::chao::polynomial<T, U>, int>> factors;

    if (f.degree() <= 1) {
        factors.emplace_back(f, 1);
        return factors;
    }
    factors = square_free(f);

    // sqf : square free factor
    // output : factorization of sqf
    auto berlekamp = [](const polynomial_type& sqf)
    -> std::list<std::pair<polynomial_type, int>>
    {
        std::list<std::pair<polynomial_type, int>> F;
        F.emplace_back(sqf, 1);
        // Construct Petr-Berlekamp Matrix
        Eigen::MatrixX<field_type> pbm;
        pbm.setZero(sqf.degree(), sqf.degree());
        const polynomial_type xq_rem = bi_pow(polynomial_type::variable(), field_type::order, sqf);

        for (U i = 0; i < sqf.degree(); ++i) {
            polynomial_type xqi_rem = bi_pow(xq_rem, i, sqf);

            for (U j = 0; j <= xqi_rem.degree(); ++j) {
                pbm(i, j) = xqi_rem.get_poly()[j];
            }
        }
        pbm -= Eigen::MatrixX<field_type>::Identity(sqf.degree(), sqf.degree());
        // find kernel of Ptr-Berlekamp Matrix
        auto basis = detail::calc::kernel(pbm);

        for(int k = 1; k < basis.cols(); ++k) {
            std::list<std::pair<polynomial_type, int>> F1;
            while(F.size()) {
                auto g = F.back();
                F.pop_back();
                
            }
        }

        return F;
    };
    return berlekamp(factors.front().first);
}

} // namespace chao
