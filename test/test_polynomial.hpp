#pragma once
#include <cstdint>
#include <random>
#include <algorithm>

#include "chao/finite_field.hpp"
#include "chao/mp_int.hpp"
#include "chao/polynomial.hpp"
#include "chao/polynomial/detail/calc.hpp"

#include "Eigen/Core"
#include "Eigen/Dense"

#include "ouchitest/ouchitest.hpp"

OUCHI_TEST_CASE(polynomial_ff_compile_test) {
    using field_type = chao::finite_field<5, 3,3,0,1>;
    [[maybe_unused]] chao::polynomial<field_type> p;
}

OUCHI_TEST_CASE(kernel_test) {
    using field_type = chao::finite_field<5, 3,3,0,1>;
    Eigen::MatrixX<field_type> A;
    A.resize(3,3);
    A.setZero();
    A(0,0) = field_type(1); A(0,1) = field_type(2); A(0,2) = field_type(3);
    A(1,0) = field_type(2); A(1,1) = field_type(4); A(1,2) = field_type(1);

    auto k = chao::detail::calc::kernel(A);
    OUCHI_REQUIRE_EQUAL(k.rows(), 3);
    OUCHI_REQUIRE_EQUAL(k.cols(), 2);

    OUCHI_REQUIRE_EQUAL(k(0,0), field_type(3));
    OUCHI_REQUIRE_EQUAL(k(1,0), field_type(1));
    OUCHI_REQUIRE_EQUAL(k(2,0), field_type(0));

    OUCHI_REQUIRE_EQUAL(k(0,1), field_type(2));
    OUCHI_REQUIRE_EQUAL(k(1,1), field_type(0));
    OUCHI_REQUIRE_EQUAL(k(2,1), field_type(1));
}


OUCHI_TEST_CASE(polynomial_ff_str_conversion_test) {
    using field_type = chao::finite_field<5, 3,3,0,1>;

    chao::polynomial<field_type> p, q;

    p = (p.variable() * 2 + field_type(1));
    q.set_poly(p.get_str());
    OUCHI_REQUIRE_EQUAL(p.get_str(), "2x^{1}+1");
    OUCHI_REQUIRE_EQUAL(q.get_str(), p.get_str());
    OUCHI_REQUIRE_EQUAL(q, p);

    p = (p.variable() + field_type::primitive_element());
    q.set_poly(p.get_str());
    OUCHI_REQUIRE_EQUAL(p.get_str(), "1x^{1}+(1r^{1})");
    OUCHI_REQUIRE_EQUAL(q.get_str(), p.get_str());
    OUCHI_REQUIRE_EQUAL(q, p);

    p = (p.variable() * 2 + field_type::primitive_element());
    q.set_poly(p.get_str());
    OUCHI_REQUIRE_EQUAL(q.get_str(), p.get_str());
    OUCHI_REQUIRE_EQUAL(q, p);

    p = (p.variable());
    q.set_poly(p.get_str());
    OUCHI_REQUIRE_EQUAL(q.get_str(), p.get_str());
    OUCHI_REQUIRE_EQUAL(q, p);

    p = (field_type(1));
    q.set_poly(p.get_str());
    OUCHI_REQUIRE_EQUAL(q.get_str(), p.get_str());
    OUCHI_REQUIRE_EQUAL(q, p);

    p = (field_type::primitive_element());
    int buf = std::abs((int)std::random_device{}());
    p ^= buf;
    q.set_poly(p.get_str());
    OUCHI_REQUIRE_EQUAL(q.get_str(), p.get_str());
    OUCHI_REQUIRE_EQUAL(q, p);
}

OUCHI_TEST_CASE(test_polynomial_power) {
    chao::polynomial<int> x = chao::polynomial<int>::variable();
    chao::polynomial<int> f = x + 1;
    f ^= 2;
    OUCHI_REQUIRE_EQUAL(f, (x^2) + 2*x + 1);
}

OUCHI_TEST_CASE(test_square_free) {
    using field_type = chao::finite_field<5, 3,3,0,1>;
    chao::polynomial<field_type> f, g(field_type::identity());
    auto x = f.variable();
    f = (x^2) + field_type(1);
    auto ret = chao::square_free(f);
    for(auto&[p, m] : ret) {
        OUCHI_REQUIRE_EQUAL(p, (x ^ 2) + field_type(1));
        OUCHI_REQUIRE_EQUAL(m, 1);
        g *= chao::bi_pow(p, m);
    }
    OUCHI_REQUIRE_EQUAL(g, f);

    g = field_type::identity();
    f = (x^5) + field_type(2);
    ret = chao::square_free(f);
    for(auto&[p, m] : ret) {
        OUCHI_REQUIRE_EQUAL(p, x + field_type(2));
        OUCHI_REQUIRE_EQUAL(m, 5);
        g *= chao::bi_pow(p, m);
    }
    OUCHI_REQUIRE_EQUAL(g, f);

    g = field_type::identity();
    f = (x + field_type(2)) * (x + field_type(3)) * (x + field_type(4));
    ret = chao::square_free(f);
    for(auto&[p, m] : ret) {
        g *= chao::bi_pow(p, m);
    }
    OUCHI_REQUIRE_EQUAL(g, f);
}

OUCHI_TEST_CASE(test_factorize_polynomial) {
    using field_type = chao::finite_field<37, 2,1>;
    chao::polynomial<field_type> f;
    auto x = f.variable();

    f = x;
    f *= x + 1;
    f *= x + 2;
    f *= (x + 3) ^ 2;
    f *= x + 4;
    auto ret = chao::factorize(f);
    OUCHI_REQUIRE_EQUAL(ret.size(), 5u);
    chao::polynomial<field_type> g(field_type::identity());
    for(const auto&[h, e] : ret) {
        g *= h ^ e;
    }
    OUCHI_REQUIRE_EQUAL(g, f);

    f = (x - field_type(7)) * (x - field_type(14)) * (x - field_type(6));
    // f = (x - field_type(7)) * (x - field_type(23)) * (x - field_type(6));
    ret = chao::factorize(f);
    g = field_type::identity();
    for(const auto&[h, e] : ret) {
        g *= h ^ e;
    }
    OUCHI_REQUIRE_EQUAL(g, f);
}

OUCHI_TEST_CASE(test_factorize_polynomial_131) {
    // 1x^{3}+(63)x^{2}+(85)x^{1}+(65)
    // 1x^{3}+2x^{2}+2x^{1}+(109)
    using field_type = chao::finite_field<131, 2,1>;
    using gf = field_type;
    chao::polynomial<field_type> f;
    auto x = f.variable();

    f = (x^3) + gf(64) * (x^2) + gf(85) * x + gf(65);
    auto ret = chao::factorize(f);
    chao::polynomial<field_type> g(field_type::identity());
    for(const auto&[h, e] : ret) {
        g *= h ^ e;
    }
    OUCHI_REQUIRE_EQUAL(g, f);
    f = (x^3) + gf(2) * (x^2) + gf(2) * x + gf(109);
    // for(auto&[h, e]:chao::square_free(f)) {
    //     std::cout << h << ',' << e << std::endl;
    // }
    ret = chao::factorize(f);
    g=field_type::identity();
    for(const auto&[h, e] : ret) {
        g *= h ^ e;
    }
    OUCHI_REQUIRE_EQUAL(g, f);
}

OUCHI_TEST_CASE(test_constexpr_polynomial) {
    constexpr chao::polynomial<int, chao::detail::fixed_length<3>> p{1,2,3};
    static_assert(p[0] == 1);
    static_assert(p[1] == 2);
    static_assert(p[2] == 3);
    static_assert(p.degree() == 2);

    static_assert((chao::const_polynomial<1,2,3>) == p);
    using namespace chao::literals;
    [[maybe_unused]]
    constexpr chao::gf_t<5, chao::non_type_sequence<3_i128, 3_i128, 0_i128, 1_i128>> f{};
}

// OUCHI_TEST_CASE(test_polynomial_power) {
//     using field_type = chao::finite_field<5, 3,3,0,1>;
//     using namespace chao::literals;
//     constexpr chao::int128_t exp = 1_i128 << 32;
//     chao::polynomial<field_type, chao::int128_t> f;
//     auto x = f.variable();
//     x ^= exp;
//     OUCHI_REQUIRE_EQUAL(x.get_str(), "1x^{" + to_string(exp) + "}");
// }
