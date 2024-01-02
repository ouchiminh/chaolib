#pragma once
#include <cstdint>
#include <random>
#include <algorithm>

#include "chao/modint.hpp"
#include "chao/mp_int/math.hpp"
#include "ouchitest/ouchitest.hpp"

OUCHI_TEST_CASE(test_is_prime) {
    using namespace chao;
    using namespace chao::literals;
    OUCHI_REQUIRE_TRUE(is_prime_number(3));
    OUCHI_REQUIRE_TRUE(is_prime_number(11));
    OUCHI_REQUIRE_TRUE(is_prime_number(353));
    OUCHI_REQUIRE_TRUE(is_prime_number(3_i128));
    OUCHI_REQUIRE_TRUE(is_prime_number(11_i128));
    OUCHI_REQUIRE_TRUE(is_prime_number(353_i128));
    OUCHI_REQUIRE_TRUE(is_prime_number(499_i128));


    OUCHI_REQUIRE_TRUE(!is_prime_number(4));
    OUCHI_REQUIRE_TRUE(!is_prime_number(49));
    OUCHI_REQUIRE_TRUE(!is_prime_number(176'147));
    OUCHI_REQUIRE_TRUE(!is_prime_number(4_i128));
    OUCHI_REQUIRE_TRUE(!is_prime_number(49_i128));
    OUCHI_REQUIRE_TRUE(!is_prime_number(176'147_i128));
}

OUCHI_TEST_CASE(test_factorize_int) {
    {
        auto m = chao::factorize(37);
        OUCHI_REQUIRE_EQUAL(m.size(), 1u);
        OUCHI_REQUIRE_EQUAL(m[37], 1);
    }
    {
        auto m = chao::factorize(2*2);
        OUCHI_REQUIRE_EQUAL(m.size(), 1u);
        OUCHI_REQUIRE_EQUAL(m[2], 2);
    }
    {
        auto m = chao::factorize(3*2);
        OUCHI_REQUIRE_EQUAL(m.size(), 2u);
        OUCHI_REQUIRE_EQUAL(m[2], 1);
        OUCHI_REQUIRE_EQUAL(m[3], 1);
    }
    {
        auto m = chao::factorize(3*3* 5*5 * 19 * 19 * 19);
        OUCHI_REQUIRE_EQUAL(m.size(), 3u);
        OUCHI_REQUIRE_EQUAL(m[3], 2);
        OUCHI_REQUIRE_EQUAL(m[5], 2);
        OUCHI_REQUIRE_EQUAL(m[19], 3);
    }
}
