#pragma once
#include <iostream>
#include "ouchitest/ouchitest.hpp"

#include "chao/modint.hpp"

#include "chao/finite_field.hpp"


OUCHI_TEST_CASE(test_ff_is_square) {
    {
        using gf5_3 = chao::finite_field<5, 1,1,0,1>;
        OUCHI_REQUIRE_EQUAL(gf5_3::order, 125);
        OUCHI_REQUIRE_TRUE(!chao::is_square(gf5_3(2)));
        OUCHI_REQUIRE_TRUE(!chao::is_square(gf5_3(3)));
        OUCHI_REQUIRE_TRUE(chao::is_square(gf5_3(1)));
        OUCHI_REQUIRE_TRUE(chao::is_square(gf5_3(4)));
    }
}
