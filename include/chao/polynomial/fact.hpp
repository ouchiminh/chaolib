#pragma once

#include <cstddef>
#include <cstdint>
#include <list>
#include <random>

#include "polynomial.hpp"
#include "../finite_field.hpp"
#include "../mp_int/math.hpp"
#include "../../Eigen/Core"

#include "detail/calc.hpp"

namespace chao {

template<detail::ff_expr T, class U>
[[nodiscard]]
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
            g = g.to_monique();
            if(g != field_type::identity()) ret.emplace_back(g, m);
        }
    }
    if (f.degree() > 0) {
        constexpr auto p = field_type::characteristic;
        constexpr auto exp = expr_to_entity(field_type::order / p);
        std::list<std::pair<::chao::polynomial<field_type, U>, int>> ret2;
        ::chao::polynomial<T, U> g(field_type::zero());
        for(U i = 0; i <= f.degree(); i += p) {
            g += bi_pow(f.get_poly()[i], exp) * (::chao::polynomial<field_type, U>::variable() ^ expr_to_entity(i / p));
        }
        ret2 = square_free(g);
        for(auto&[_, m] : ret2) m *= p;
        ret.splice(ret.end(), std::move(ret2));
    }
    return ret;
}

template<class F>
void print_matrix(const Eigen::MatrixX<F>& m) {
    for(int i = 0; i < m.rows(); ++i) {
        for(int j = 0; j < m.cols(); ++j) {
            std::cout << m(i, j) << " ";
        }
        std::cout << "\n";
    }
    std::cout << "===========\n";
}

template<detail::ff_expr T, std::integral U>
[[nodiscard]]
std::list<std::pair<::chao::polynomial<T, U>, int>> berlekamp(const ::chao::polynomial<T, U>& sqf) {
    using field_type = typename T::field_type;
    using polynomial_type = ::chao::polynomial<field_type, U>;

    static_assert(field_type::characteristic > 2, "even characteristic is not supported");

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
    // print_matrix(pbm);
    pbm -= Eigen::MatrixX<field_type>::Identity(sqf.degree(), sqf.degree());
    // find kernel of Petr-Berlekamp Matrix
    auto basis = detail::calc::kernel(pbm);

#ifdef DEBUG
    std::cout << sqf << "\n";
    std::cout << "pbm\n";
    print_matrix(pbm);
    print_matrix(detail::calc::gauss_elimination(pbm));
    std::cout << "basis\n";
    print_matrix(basis);
#endif
    if (basis.cols() <= 1) return {{sqf, 1}};

    // construct polynomial whose coefficients are the basis column
    std::vector<polynomial_type> basis_polynomial;
    basis_polynomial.reserve(basis.cols());
    for(int k = 0; k < basis.cols(); ++k) {
        polynomial_type g;
        for(int l = 0; l < basis.rows(); ++l) {
            g += basis(l, k) * (::chao::polynomial<field_type, U>::variable() ^ l);
        }
        basis_polynomial.push_back(std::move(g));
    }
    // make random linear combination of basis_polynomial

    std::list<std::pair<polynomial_type, int>> F;
    random_int_generator<std::mt19937_64, typename field_type::int_type> rnd{std::random_device{}()};
    do {
        // https://miz-ar.info/math/algebraic-real/posts/11-factorization3.html
        // TODO: http://www.math.kobe-u.ac.jp/Asir/ca.pdf  p.49
        constexpr auto exp = expr_to_entity((field_type::order - 1) / 2);
        polynomial_type g;
        for(int i = 0; i < basis.cols(); ++i) {
            g += basis_polynomial[i] * field_type::random(rnd);
        }
        auto h = gcd(sqf, bi_pow(g, exp, sqf) - field_type::identity());
        if (h.degree() == sqf.degree() || h.degree() == 0) continue;
        F.splice(F.end(), berlekamp(h));
        F.splice(F.end(), berlekamp(sqf / h));
    } while(F.size() < (size_t)basis.cols());

    return F;
}

template<detail::ff_expr T, std::integral U>
[[nodiscard]]
std::list<std::pair<::chao::polynomial<T, U>, int>> factorize(const ::chao::polynomial<T, U>& f) {
    std::list<std::pair<::chao::polynomial<T, U>, int>> factors;

    if (f.degree() <= 1) {
        factors.emplace_back(f, 1);
        return factors;
    }
    factors = square_free(f);

    for(auto itr = factors.begin(); itr != factors.end();) {
        auto sq_factors = berlekamp(itr->first);
        for(auto& [p, m] : sq_factors) {
            factors.emplace(itr, std::move(p), m * itr->second);
        }
        itr = factors.erase(itr);
    }
    return factors;
}

} // namespace chao
