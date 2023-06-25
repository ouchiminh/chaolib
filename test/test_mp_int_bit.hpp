#pragma once
#include "chao/mp_int.hpp"
#include "ouchitest/ouchitest.hpp"

OUCHI_TEST_CASE(test_mp_int_countr_zero) {
    using namespace chao;
    mp_int<sign::mp_unsigned, 128> value = 1 << 24;

    OUCHI_REQUIRE_EQUAL(countr_zero(value), 24u);
    value <<= 1;
    OUCHI_REQUIRE_EQUAL(countr_zero(value), 25u);
    value <<= 1;
    OUCHI_REQUIRE_EQUAL(countr_zero(value), 26u);
    value <<= 1;
    OUCHI_REQUIRE_EQUAL(countr_zero(value), 27u);

    value = 1;
    value <<= 64;
    OUCHI_REQUIRE_EQUAL(countr_zero(value), 64u);
    value <<= 1;
    OUCHI_REQUIRE_EQUAL(countr_zero(value), 65u);
    value <<= 1;
    OUCHI_REQUIRE_EQUAL(countr_zero(value), 66u);

    value = 0;
    OUCHI_REQUIRE_EQUAL(countr_zero(value), 128u);
}
