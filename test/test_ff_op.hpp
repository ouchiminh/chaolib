#pragma once
#include <iostream>
#include "ouchitest/ouchitest.hpp"

#include "chao/modint.hpp"

#include "chao/finite_field.hpp"

OUCHI_TEST_CASE(test_ff_xmul) {
    using mod5 = chao::modint<chao::mod<5>>;
    auto p = chao::detail::template calc_mul_table<mod5, 1,1,0,1>();
    std::array<mod5, 4> a{mod5(4),mod5(4),mod5(0),mod5(0)};
    for(int i = 0; i < 4; ++i) {
        OUCHI_CHECK_EQUAL(p[3][i].get(), a[i].get());
    }
}

OUCHI_TEST_CASE(test_ff_addition) {
    using gf5_4 = chao::finite_field<5, 1,1,0,1>;
    
    gf5_4 a = gf5_4::zero(), b = gf5_4::identity();
    a += b;
    OUCHI_REQUIRE_EQUAL(a, gf5_4::identity());
    b += gf5_4::zero();
    OUCHI_REQUIRE_EQUAL(b, gf5_4::identity());
}

OUCHI_TEST_CASE(test_ff_addition_op) {
    using gf5_4 = chao::finite_field<5, 1,1,0,1>;
    gf5_4 a = gf5_4::zero(), b = gf5_4::identity(), c;

    c = a + b;

    OUCHI_REQUIRE_EQUAL(c, gf5_4::identity());

}
