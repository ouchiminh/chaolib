#pragma once
#include <cstdint>
#include <random>
#include <algorithm>

#include "chao/mp_int.hpp"
#include "chao/modint.hpp"
#include "chao/finite_field.hpp"
#include "chao/polynomial.hpp"
#include "chao/hyperelliptic.hpp"

#include "ouchitest/ouchitest.hpp"

OUCHI_TEST_CASE(test_mp_int_hash) {
    chao::uint256_t a, b;
    chao::uint128_t c, d;
    chao::random_int_generator<std::mt19937_64, chao::uint256_t> gen;
    std::mt19937_64 r{std::random_device{}()};
    std::hash<chao::uint256_t> h;

    a = 1;
    c = 1;
    b = 0;
    d = 0;

    OUCHI_REQUIRE_TRUE(h(a) != h(b));
    OUCHI_REQUIRE_TRUE(h(a) == h(a));
    OUCHI_REQUIRE_TRUE(h(b) == h(b));
    OUCHI_REQUIRE_TRUE(h(a) == h(c));
    OUCHI_REQUIRE_TRUE(h(b) == h(d));

    a <<= 64;
    c <<= 64;
    OUCHI_REQUIRE_TRUE(h(a) != 1U);
    OUCHI_REQUIRE_TRUE(h(c) != 1U);
    OUCHI_REQUIRE_EQUAL(h(a), h(c));
    OUCHI_REQUIRE_EQUAL(h(b), 0U);

    b = a = gen(r);
    OUCHI_REQUIRE_EQUAL(h(a), h(b));

    b = gen(r);
    OUCHI_CHECK_TRUE(h(a) != h(b));

    a = c = gen(r);
    OUCHI_REQUIRE_EQUAL(h(a), h(c));
}

OUCHI_TEST_CASE(test_modint_hash) {
    {
        chao::modint<chao::mod<127>> a, b;
        std::hash<chao::modint<chao::mod<127>>> h;
        chao::random_int_generator<std::mt19937_64, int> gen;
        std::mt19937_64 r{std::random_device{}()};
        a = 1;
        b = 0;

        OUCHI_REQUIRE_TRUE(h(a) != h(b));
        OUCHI_REQUIRE_EQUAL(h(a), h(a));
        OUCHI_REQUIRE_EQUAL(h(b), h(b));

        a = gen(r);
        b = gen(r) + 1;
        OUCHI_CHECK_TRUE(h(a) != h(b));
    }
    {
        using namespace chao::literals;
        chao::modint<chao::mod<127_i128>> a, b;
        std::hash<chao::modint<chao::mod<127_i128>>> h;
        chao::random_int_generator<std::mt19937_64, chao::int128_t> gen;
        std::mt19937_64 r{std::random_device{}()};
        a = 1;
        b = 0;

        OUCHI_REQUIRE_TRUE(h(a) != h(b));
        OUCHI_REQUIRE_EQUAL(h(a), h(a));
        OUCHI_REQUIRE_EQUAL(h(b), h(b));

        a = gen(r);
        b = gen(r) + 1;
        OUCHI_CHECK_TRUE(h(a) != h(b));
    }
    {
        using namespace chao::literals;
        using mod = chao::dynamic_modulus<int>;
        chao::modint<mod> a(mod(127)), b(mod(127));
        std::hash<chao::modint<mod>> h;
        chao::random_int_generator<std::mt19937_64, int> gen;
        std::mt19937_64 r{std::random_device{}()};
        a = 1;
        b = 0;

        OUCHI_REQUIRE_TRUE(h(a) != h(b));
        OUCHI_REQUIRE_EQUAL(h(a), h(a));
        OUCHI_REQUIRE_EQUAL(h(b), h(b));

        a = gen(r);
        b = gen(r) + 1;
        OUCHI_CHECK_TRUE(h(a) != h(b));
    }
    {
        using namespace chao::literals;
        using mod = chao::dynamic_modulus<chao::int256_t>;
        chao::modint<mod> a(mod(127)), b(mod(127));
        std::hash<chao::modint<mod>> h;
        chao::random_int_generator<std::mt19937_64, chao::int256_t> gen;
        std::mt19937_64 r{std::random_device{}()};
        a = 1;
        b = 0;

        OUCHI_REQUIRE_TRUE(h(a) != h(b));
        OUCHI_REQUIRE_EQUAL(h(a), h(a));
        OUCHI_REQUIRE_EQUAL(h(b), h(b));

        a = gen(r);
        b = gen(r) + 1;
        OUCHI_CHECK_TRUE(h(a) != h(b));
    }
}

OUCHI_TEST_CASE(test_polynomial_hash) {
    using gf = chao::finite_field<5, 3,3,0,1>;
    using poly = chao::polynomial<gf>;
    std::hash<poly> h;
    poly a, b, x = poly::variable();

    a = x;
    b = gf(1);

    OUCHI_REQUIRE_TRUE(h(a) != h(b));
}
