#pragma once
#include <sstream>
#include <string>
#include <string_view>

#include "chao/finite_field.hpp"
#include "chao/finite_field/io.hpp"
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

OUCHI_TEST_CASE(test_ff_input) {
    using gf5_3 = chao::finite_field<5, 3,3,0,1>;
    // 文字列からgf5_3への変換テスト
    std::string_view str = "4";
    gf5_3 value = chao::from_string<gf5_3>(std::string(str));

    OUCHI_REQUIRE_EQUAL(chao::to_string(value), str);

    value = chao::from_string<5,3,3,0,1>(std::string(str));
    OUCHI_REQUIRE_EQUAL(chao::to_string(value), str);

    str = "2r^{2}+3r^{1}+3";
    value = chao::from_string<gf5_3>(std::string(str));

    OUCHI_REQUIRE_EQUAL(chao::to_string(value), str);

    str = "2r^{3}+3r^{1}+3";
    OUCHI_CHECK_THROW((void)chao::from_string<gf5_3>(std::string(str)), std::out_of_range);

}
