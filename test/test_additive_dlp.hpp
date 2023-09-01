#pragma once
#include <cassert>
#include <iostream>
#include <vector>
#include "ouchitest/ouchitest.hpp"

#include "chao/modint.hpp"
#include "chao/mp_int.hpp"
#include "chao/finite_field.hpp"
#include "chao/group.hpp"


OUCHI_TEST_CASE(test_finite_field_dlp) {
    using gf = chao::finite_field<181, 2,1>;
    gf g, x;
    int exp;
    exp = std::random_device{}() % 181;
    g = 1;
    x = exp*g;
    std::cout << g << std::endl;
    auto lambda = chao::rho_dlp(g, x, 181, chao::random_walk<chao::group::additive, gf, int>{150, 181});
    OUCHI_REQUIRE_EQUAL(lambda * g, x);
    OUCHI_REQUIRE_EQUAL(lambda, exp);
}
