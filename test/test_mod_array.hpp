#pragma once
#include <cstdint>
#include <random>
#include <algorithm>
#include <vector>

#include "chao/modint.hpp"
#include "chao/mp_int/math.hpp"
#include "ouchitest/ouchitest.hpp"

OUCHI_TEST_CASE(test_mod_array_instantiation) {
    using modint = chao::modint<chao::dynamic_modulus<int>>;
    modint a(2, std::in_place, 3);
    modint b(8, std::in_place, 19);
    modint c(12, std::in_place, 23);
    modint d(19, std::in_place, 29);
    modint e(3, std::in_place, 31);
    chao::mod_valarray<int> ma{a,b,c,d,e};
    chao::mod_valarray<int> mb{a,b,c,d,e};

    ma += mb;
    ma -= mb;
    ma *= mb;
    ma /= mb;

}
