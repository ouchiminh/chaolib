#pragma once
#include <cassert>
#include <iostream>
#include <vector>
#include "ouchitest/ouchitest.hpp"

#include "chao/modint.hpp"
#include "chao/mp_int.hpp"
#include "chao/finite_field.hpp"
#include "chao/group.hpp"

OUCHI_TEST_CASE(test_finite_field_m_dlp) {
    using gf = chao::finite_field<181, 2,1>;
    gf g, x;
    auto exp = std::random_device{}() % 180;
    g = gf::generator();
    x = chao::bi_pow(g, exp);
    auto lambda = chao::rho_dlp<chao::group::multiplicative>(g, x, 180);
    OUCHI_CHECK_EQUAL(bi_pow(g, lambda), x);
    OUCHI_REQUIRE_EQUAL(lambda, (int)exp);
}

OUCHI_TEST_CASE(test_2ext_finite_field_m_dlp) {
    using gf = chao::finite_field<181, 2,177,1>;
    using order_type = typename gf::order_type;
    constexpr order_type order = gf::order - 1;
    gf g, x;
    order_type exp;
    exp = std::random_device{}() % order;
    g = gf::generator();
    x = chao::bi_pow(g, exp);
    auto lambda = chao::rho_dlp<chao::group::multiplicative>(g, x, order);
    OUCHI_CHECK_EQUAL(bi_pow(g, lambda), x);
    OUCHI_REQUIRE_EQUAL(lambda, exp);
}

OUCHI_TEST_CASE(test_random_walk) {
    using gf = chao::finite_field<181, 179,6,0,1>;
    // using gf = chao::finite_field<181, 2,177,1>;
    constexpr int order = chao::expr_to_entity(gf::order - 1);
    gf y, g, x;
    int exp, a, b;
    exp = std::random_device{}() % order;
    g = gf::generator();
    x = chao::bi_pow(g, exp);

    OUCHI_REQUIRE_EQUAL(bi_pow(g, 4), g * g * g * g);
    OUCHI_REQUIRE_EQUAL(bi_pow(g, 4), 175 * (g*g) + 2 * g);

    OUCHI_REQUIRE_EQUAL(bi_pow(g, 15), 68 * (g*g) + 64 * g + 44);
    OUCHI_REQUIRE_EQUAL(g * (68 * (g*g) + 64 * g + 44), bi_pow(g, 16));
    OUCHI_REQUIRE_EQUAL(bi_pow(g, 16), 64 * (g*g) + 179 * g + 136);

    chao::random_walk<chao::group::multiplicative, gf, int> rw(g, x, (int)order);
    y = rw(g,x,a,b);
    for (int i = 0; i < 10; ++i) {
        int index = rw.hash2index(y);
        std::cout << i << ' ';
        OUCHI_REQUIRE_EQUAL(rw.r[index], rw.group_op(g, x, rw.alpha[index], rw.beta[index]));
        OUCHI_REQUIRE_EQUAL(y, rw.group_op(g,x,a,b));
        std::cout << rw.r[index] << " * " << y << '\n';
        std::cout << rw.alpha[index] << " * " << x << '\n';
        std::cout << rw.beta[index] << " * " << g << '\n';
        OUCHI_REQUIRE_EQUAL(rw.r[index] * y, rw.group_op(g, x, rw.alpha[index] + a, rw.beta[index] + b));

        y = rw(y, a, b);
        OUCHI_REQUIRE_EQUAL(y, rw.group_op(g,x,a,b));
    }
}

// OUCHI_TEST_CASE(test_3ext_finite_field_m_dlp) {
//     using gf = chao::finite_field<181, 179,6,0,1>;
//     using order_type = typename gf::order_type;
//     constexpr order_type order = gf::order - 1;
//     gf g, x;
//     order_type exp;
//     exp = std::random_device{}() % order;
//     g = gf::generator();
//     x = chao::bi_pow(g, exp);
//     auto lambda = chao::rho_dlp<chao::group::multiplicative>(g, x, order);
//     OUCHI_CHECK_EQUAL(bi_pow(g, lambda), x);
//     OUCHI_REQUIRE_EQUAL(lambda, exp);
// }

OUCHI_TEST_CASE(test_ext_finite_field_m_dlp) {
    // using gf = chao::finite_field<181, 2,105,6,0,1>;
    using gf = chao::finite_field<5, 3,3,0,1>;
    using order_type = typename gf::order_type;
    constexpr order_type order = gf::order - 1;
    gf g, x;
    order_type exp;
    exp = std::random_device{}() % order;
    g = gf::generator();
    x = chao::bi_pow(g, exp);
    auto lambda = chao::rho_dlp<chao::group::multiplicative>(g, x, order);
    OUCHI_CHECK_EQUAL(bi_pow(g, lambda), x);
    OUCHI_REQUIRE_EQUAL(lambda, exp);
}
