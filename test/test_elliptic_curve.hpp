#pragma once

#include "ouchitest/ouchitest.hpp"

#include "chao/finite_field.hpp"
#include "chao/modint.hpp"
#include "chao/elliptic_curve.hpp"

OUCHI_TEST_CASE(ec_compile_test) {
    {
        using field = chao::finite_field<5,1,1,0,1>;
        chao::elliptic_curve<field(1), field(4)> ec;
        (void)ec;
    }
    {
        using field = chao::modint<chao::mod<5>>;
        chao::elliptic_curve<field(1), field(4)> ec;
        (void)ec;
    }
    {
        using namespace chao::literals;
        using field = chao::finite_field<5_i128,1_i128,1_i128,0_i128,1_i128>;
        chao::elliptic_curve<field(1_i128), field(4_i128)> ec;
        (void)ec;
    }
    {
        using namespace chao::literals;
        using field = chao::modint<chao::mod<5_i128>>;
        chao::elliptic_curve<field(1_i128), field(4_i128)> ec;
        (void)ec;
    }

}
