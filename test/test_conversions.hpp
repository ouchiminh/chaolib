#pragma once
#include <sstream>

#include "chao/finite_field.hpp"
#include "chao/modint.hpp"

#include "ouchitest/ouchitest.hpp"

OUCHI_TEST_CASE(test_modint_str) {
    using namespace chao;
    {
        modint<mod<13>> value{5};
        OUCHI_REQUIRE_EQUAL(to_string(value), "5");
    }
    {
        modint<mod<13_i128>> value{5};
        OUCHI_REQUIRE_EQUAL(to_string(value), "5");
    }
}

OUCHI_TEST_CASE(test_modint_input) {
    using namespace chao;
    {
        modint<mod<13>> value;
        std::stringstream ss("4");
        ss >> value;
        OUCHI_REQUIRE_EQUAL(value.get(), 4);
    }
    {
        modint<mod<13_i128>> value;
        std::stringstream ss("4");
        ss >> value;
        OUCHI_REQUIRE_EQUAL(value.get(), 4);
    }
}
