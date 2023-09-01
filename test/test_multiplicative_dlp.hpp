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
    auto lambda = chao::rho_dlp(g, x, 180, chao::random_walk<chao::group::multiplicative, gf, int>{30, 180});
    OUCHI_CHECK_EQUAL(bi_pow(g, lambda), x);
    OUCHI_REQUIRE_EQUAL(lambda, (int)exp);
}

OUCHI_TEST_CASE(test_ext_finite_field_m_dlp) {
    using gf = chao::finite_field<181, 179,6,0,1>;
    using order_type = typename gf::order_type;
    constexpr order_type order = gf::order - 1;
    gf g, x;
    order_type exp;
    exp = std::random_device{}() % order;
    g = gf::generator();
    x = chao::bi_pow(g, exp);
    auto lambda = chao::rho_dlp(g, x, order, chao::random_walk<chao::group::multiplicative, gf, order_type>{30, order});
    OUCHI_CHECK_EQUAL(bi_pow(g, lambda), x);
    OUCHI_REQUIRE_EQUAL(lambda, exp);
}
