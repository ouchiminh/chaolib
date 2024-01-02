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

OUCHI_TEST_CASE(test_mod_valarray_plus_op) {
    using modint = chao::modint<chao::dynamic_modulus<int>>;
    modint a(2, std::in_place, 3);
    modint b(8, std::in_place, 19);
    modint c(12, std::in_place, 23);
    modint d(19, std::in_place, 29);
    modint e(3, std::in_place, 31);
    chao::mod_valarray<int> ma{a,b,c,d,e};
    chao::mod_valarray<int> mb{a,b,c,d,e};

    OUCHI_CHECK_EQUAL(ma[0].get(), 2);
    OUCHI_CHECK_EQUAL(ma[1].get(), 8);
    OUCHI_CHECK_EQUAL(ma[2].get(), 12);
    OUCHI_CHECK_EQUAL(ma[3].get(), 19);
    OUCHI_CHECK_EQUAL(ma[4].get(), 3);

    ma += mb;
    OUCHI_CHECK_EQUAL(ma[0].get(), 1);
    OUCHI_CHECK_EQUAL(ma[1].get(), 16);
    OUCHI_CHECK_EQUAL(ma[2].get(), 1);
    OUCHI_CHECK_EQUAL(ma[3].get(), 9);
    OUCHI_CHECK_EQUAL(ma[4].get(), 6);

    ma = ma + mb;
    OUCHI_CHECK_EQUAL(ma[0].get(), 0);
    OUCHI_CHECK_EQUAL(ma[1].get(), 5);
    OUCHI_CHECK_EQUAL(ma[2].get(), 13);
    OUCHI_CHECK_EQUAL(ma[3].get(), 28);
    OUCHI_CHECK_EQUAL(ma[4].get(), 9);
}

OUCHI_TEST_CASE(test_mod_valarray_div_op) {
    using modint = chao::modint<chao::dynamic_modulus<int>>;
    modint a(2, std::in_place, 3);
    modint b(8, std::in_place, 19);
    modint c(12, std::in_place, 23);
    modint d(19, std::in_place, 29);
    modint e(3, std::in_place, 31);
    chao::mod_valarray<int> ma{a,b,c,d,e};
    chao::mod_valarray<int> mb{a,b,c,d,e};

    ma /= mb;
    OUCHI_CHECK_EQUAL(ma[0].get(), 1);
    OUCHI_CHECK_EQUAL(ma[1].get(), 1);
    OUCHI_CHECK_EQUAL(ma[2].get(), 1);
    OUCHI_CHECK_EQUAL(ma[3].get(), 1);
    OUCHI_CHECK_EQUAL(ma[4].get(), 1);

}
