#pragma once
#include <iostream>
#include "ouchitest/ouchitest.hpp"

#include "chao/modint.hpp"

#include "chao/finite_field.hpp"


OUCHI_TEST_CASE(test_ff_is_square) {
    {
        using gf5_3 = chao::finite_field<5, 3,3,0,1>;
        OUCHI_REQUIRE_EQUAL(gf5_3::order, 125u);
        OUCHI_REQUIRE_TRUE(!chao::is_square(gf5_3(2)));
        OUCHI_REQUIRE_TRUE(!chao::is_square(gf5_3(3)));
        OUCHI_REQUIRE_TRUE(chao::is_square(gf5_3(1)));
        OUCHI_REQUIRE_TRUE(chao::is_square(gf5_3(4)));
    }
    {
        using gf11 = chao::finite_field<11, 9, 1>;
        OUCHI_REQUIRE_EQUAL(gf11::order, 11u);
        OUCHI_REQUIRE_TRUE(chao::is_square(gf11(4)));
        OUCHI_REQUIRE_TRUE(chao::is_square(gf11(9)));
    }
}

OUCHI_TEST_CASE(test_ff_find_non_square) {
    {
        using gf5 = chao::finite_field<5, 2,1>;
        auto value = chao::find_non_square<gf5>();
        OUCHI_REQUIRE_TRUE(!chao::is_square(value));
    }
    {
        using gf3_4 = chao::finite_field<3, 2,0,0,2,1>;
        auto value = chao::find_non_square<gf3_4>();
        OUCHI_REQUIRE_TRUE(!chao::is_square(value));
    }
}

OUCHI_TEST_CASE(test_ff_square_root) {
    {
        using gf5 = chao::finite_field<5, 2,1>;
        OUCHI_REQUIRE_EQUAL(sqrt(gf5::identity()), gf5::identity());
        auto r = sqrt(gf5(4));
        OUCHI_REQUIRE_TRUE(r == gf5(2) || r == gf5(3));
    }
    {
        using gf5_3 = chao::finite_field<5, 3,3,0,1>;
        OUCHI_REQUIRE_EQUAL(sqrt(gf5_3::identity()), gf5_3::identity());
        gf5_3 x = gf5_3(4);
        gf5_3 r = sqrt(x);
        OUCHI_REQUIRE_EQUAL(x, r^2);

        auto sq = (gf5_3::primitive_element() * gf5_3::primitive_element()).evaluate();
        auto sqrt = chao::sqrt(sq);
        OUCHI_REQUIRE_EQUAL(sq, sqrt * sqrt);
    }
}
