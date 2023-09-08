#pragma once
#include <cassert>
#include <iostream>
#include <vector>
#include "ouchitest/ouchitest.hpp"

#include "chao/modint.hpp"
#include "chao/mp_int.hpp"
#include "chao/finite_field.hpp"
#include "chao/hyperelliptic.hpp"
#include "chao/group.hpp"


OUCHI_TEST_CASE(test_finite_field_dlp) {
    using gf = chao::finite_field<181, 2,1>;
    gf g, x;
    int exp;
    exp = std::random_device{}() % 181;
    g = 1;
    x = exp*g;
    auto lambda = chao::rho_dlp<chao::group::additive>(g, x, gf::order);
    OUCHI_REQUIRE_EQUAL(lambda, exp);
    OUCHI_REQUIRE_EQUAL(lambda * g, x);
}

OUCHI_TEST_CASE(test_g1_hyperelliptic_dlp) {
    using gf = chao::finite_field<181, 179,6,0,1>;
    using namespace chao::literals::mp_int_literals;
    using ring = chao::polynomial<gf>;
    const ring x = ring::variable();
    const int l = 130;
    constexpr gf r = gf::generator();
    ring f = (x-1)*(x-2)*(x-3);
    chao::hyperelliptic<gf> h(f);

    auto d = h.get_divisor(
        x + (83*r*r + 18*r + 161),
        ring(131*r*r + 113*r + 72)
    );
    auto d2 = l*d;

    auto lambda = chao::rho_dlp<chao::group::additive>(d, d2, 148145_i128);

    OUCHI_REQUIRE_EQUAL(lambda, l);
    OUCHI_REQUIRE_EQUAL(lambda * d, d2);
}

OUCHI_TEST_CASE(test_g1_hyperelliptic_fixed_length_poly_dlp) {
    using gf = chao::finite_field<181, 179,6,0,1>;
    using namespace chao::literals::mp_int_literals;
    using ring = chao::polynomial<gf>;
    const ring x = ring::variable();
    const int l = 130;
    constexpr gf r = gf::generator();
    ring f = (x-1)*(x-2)*(x-3);
    chao::hyperelliptic<gf, chao::detail::fixed_length<5>> h(f);
    auto d = h.get_divisor(
        x + (83*r*r + 18*r + 161),
        ring(131*r*r + 113*r + 72)
    );
    auto d2 = l*d;

    auto lambda = chao::rho_dlp<chao::group::additive>(d, d2, 148145_i128);

    OUCHI_REQUIRE_EQUAL(lambda, l);
    OUCHI_REQUIRE_EQUAL(lambda * d, d2);
}
