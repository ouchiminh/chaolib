#pragma once
#include <cstdint>
#include <random>
#include <algorithm>
#include <vector>

#include "chao/modint.hpp"
#include "chao/mp_int/math.hpp"
#include "ouchitest/ouchitest.hpp"

OUCHI_TEST_CASE(test_modint_addition) {
    using namespace chao::literals;
    chao::modint<chao::mod<23_i128>> a(1), b(2), c;
    c = a + b;
    OUCHI_REQUIRE_EQUAL(c.get(), 3);
    c = a - b;
    OUCHI_REQUIRE_EQUAL(c.get(), 22);
    for(int i = 1; i < 23; ++i) {
        for(int j = 1; j < 23; ++j) {
            a = i;
            b = j;
            c = a + b;
            OUCHI_REQUIRE_EQUAL(c.get(), (i + j) % 23);
        }
    }
}

OUCHI_TEST_CASE(test_mod_multiplication) {
    using namespace chao::literals;
    chao::modint<chao::mod<23_i128>> a(1), b(2), c;

    for(int i = 1; i < 23; ++i) {
        for(int j = 1; j < 23; ++j) {
            a = i;
            b = j;
            c = a * b;
            OUCHI_REQUIRE_EQUAL(c.get(), i * j % 23);
        }
    }
}

OUCHI_TEST_CASE(test_mod_scalar_mul) {
    chao::modint<chao::mod<23>> a(1), b(2), c;
    a *= 3;
    OUCHI_REQUIRE_EQUAL(a.get(), 3);
    a = 1;
    c = 3 * a;
    OUCHI_REQUIRE_EQUAL(c.get(), 3);
    c = 14 * b;
    OUCHI_REQUIRE_EQUAL(c.get(), 5);
    b = 4;
    c = 22 * b;
    OUCHI_REQUIRE_EQUAL(c.get(), 19);
}

OUCHI_TEST_CASE(test_mod_division) {
    using namespace chao::literals;
    chao::modint<chao::mod<23_i128>> a(1), b(2), c;

    for(int i = 1; i < 23; ++i) {
        for(int j = 1; j < 23; ++j) {
            a = i;
            b = j;
            c = a / b;
            OUCHI_REQUIRE_EQUAL(c.get(), chao::mod_abs(i * std::get<1>(chao::ex_gcd(j, 23)), 23));
        }
    }
}

OUCHI_TEST_CASE(test_modint_all_value_short) {
    typedef chao::modint<chao::mod<(short)127>> modint;

    OUCHI_REQUIRE_EQUAL((modint(127) * modint(127)).evaluate().get(), 0);
    for(int i = 0; i < (1 << 13); ++i) {
        for(int j = 0; j < (1 << 13); ++j) {
            modint a(i), b(j);
            OUCHI_REQUIRE_EQUAL((a * b).evaluate().get(), chao::mod_abs(i * j, 127));
        }
    }
}

OUCHI_TEST_CASE(test_modint_inv) {
    using namespace chao::literals;
    typedef chao::modint<chao::mod<23_i128>> modint;
    modint a(1), b(2), c;

    for(int j = 1; j < 23; ++j) {
        b = j;
        c = modint(1) / b;
        OUCHI_REQUIRE_EQUAL(c.get(), chao::mod_abs(std::get<1>(chao::ex_gcd(j, 23)), 23));
        a = c * c;
        OUCHI_REQUIRE_EQUAL((a * b * b).evaluate().get(), 1);
    }
}

OUCHI_TEST_CASE(test_modint_additive_inv) {
    using namespace chao::literals;
    typedef chao::modint<chao::mod<23>> modint;
    modint a(1), b(2);
    OUCHI_REQUIRE_EQUAL((a + (-a)).evaluate().get(), 0);
    OUCHI_REQUIRE_EQUAL((b + (-b)).evaluate().get(), 0);
    OUCHI_REQUIRE_EQUAL((-a).get(), 22);
    OUCHI_REQUIRE_EQUAL((-b).get(), 21);
}

OUCHI_TEST_CASE(test_modint_equality) {
    using namespace chao::literals;
    typedef chao::modint<chao::mod<23_i128>> modint;
    modint a(1), b(2);
    OUCHI_REQUIRE_TRUE(a != b);
    OUCHI_REQUIRE_TRUE(a != b * b);
    b = 1;
    OUCHI_REQUIRE_TRUE(a == b);
    OUCHI_REQUIRE_TRUE(a == b * b);
}


OUCHI_TEST_CASE(test_okmr) {
    using namespace chao::literals;
    constexpr auto bit_len = 384;
    constexpr auto modulo = chao::stoi<bit_len>("1140686444542216206202086934988038350474531692111");
#if 1
    typedef chao::mp_int<chao::sign::mp_signed, bit_len> mpint;
    typedef chao::modint<chao::dynamic_modulus<mpint>> modint;
    modint g(292295048183585810449704743283848056349669201184_i384, std::in_place, modulo);
    modint h = g.inv();
    OUCHI_REQUIRE_EQUAL((h * g).evaluate().get(), modint(1, std::in_place, modulo).get());
    modint i=h*h;
    OUCHI_REQUIRE_EQUAL(i.mod.get_modulus(), modulo);
    OUCHI_REQUIRE_EQUAL((i * g * g).evaluate().get(), modint(1, std::in_place, modulo).get());
#else
    using namespace chao::literals;
    typedef chao::modint<chao::mod<modulo>> modint;
    modint g(292295048183585810449704743283848056349669201184_i384);
    modint h = modint(1) / g;
    OUCHI_REQUIRE_EQUAL((h * g).evaluate().get(), modint(1).get());
    modint i=h*h;
    OUCHI_REQUIRE_EQUAL((i * g * g).evaluate().get(), modint(1).get());
#endif
}

OUCHI_TEST_CASE(test_modint_primitive_root) {
    using namespace chao::literals;
    {
        using mod5 = chao::modint<chao::mod<5>>;
        mod5 r = mod5().primitive_root();
        OUCHI_REQUIRE_TRUE(r.get() == 3 || r.get() == 2);
    }
    {
        using mod7 = chao::modint<chao::mod<7>>;
        mod7 r = mod7().primitive_root();
        OUCHI_REQUIRE_TRUE(r.get() == 3 || r.get() == 5);
    }
    {
        using mod11 = chao::modint<chao::mod<11>>;
        mod11 r = mod11().primitive_root();
        // std::cout << r.get() << '\n';
        OUCHI_REQUIRE_TRUE(
            r.get() == 2 || r.get() == 6 ||
            r.get() == 7 || r.get() == 8
        );
    }
    {
        std::int64_t pr[] = {
            3,5,12,18,19,20,26,28,29,30,33,34
        };
        using mod43 = chao::modint<chao::mod<43>>;
        const mod43 r = mod43().primitive_root();
        OUCHI_REQUIRE_TRUE(std::find(std::begin(pr), std::end(pr), r.get()) != std::end(pr));
    }
    {
        std::int64_t pr[] = {
            3,5,12,13,14,20,24,26,27,28,31,33,37,40,45,48,51,52,53,54,55,56,57,62,63,66,69,71,74,75,77,79,80,85,87,89,90,95,96,102,103,104,105,107,108,110,112,114,115,117,118,119,123,124,125,126,129,132,133,134,138,139,141,142,143,145,147,148,149,150,151,154,158,160,161,163,170,173,174,175,178,179,180,183,190,192,193,195,199,202,203,204,205,206,208,210,211,212,214,215,219,220,221,224,227,228,229,230,234,235,236,238,239,241,243,245,246,248,249,250,251,257,258,263,264,266,268,273,274,276,278,279,282,284,287,290,291,296,297,298,299,300,301,302,305,308,313,316,320,322,325,326,327,329,333,339,340,341,348,350
        };
        using mod353 = chao::modint<chao::mod<353_i128>>;
        mod353 r = mod353().primitive_root();
        OUCHI_REQUIRE_TRUE(std::find(std::begin(pr), std::end(pr), r.get()) != std::end(pr));
    }
}

OUCHI_TEST_CASE(test_modint_compound_op) {
    using modint = chao::modint<chao::mod<65537LL>>;
    modint a;
    std::mt19937 reng{ std::random_device{}() };
    std::uniform_int_distribution<int> dist(0, 65536);
    std::uniform_int_distribution<int> sw(0, 3);
    std::int64_t b;

    a = b = dist(reng);

    for(int i = 0; i < 10000; ++i) {
        modint c{dist(reng)};
        std::int64_t d = dist(reng);

        auto s = sw(reng);
        switch(s) {
        case 0:
            a += c;
            b += c.get();
            break;
        case 1:
            a -= c;
            b -= c.get();
            break;
        case 2:
            a *= c;
            b *= c.get();
            break;
        case 3:
            a *= d;
            b *= d;
            break;
        }
        b %= 65537;
    }
    OUCHI_REQUIRE_EQUAL(a.get(), chao::mod_abs<std::int64_t>(b, 65537));
}

OUCHI_TEST_CASE(test_modint_2power) {
    {
        using modint = chao::modint<chao::mod<65536>>;
        modint a(1);
        OUCHI_REQUIRE_EQUAL(a.get(), 1);

        a += a;
        OUCHI_REQUIRE_EQUAL(a.get(), 2);
        a = 3;
        a *= a.inv();
        OUCHI_REQUIRE_EQUAL(a.get(), 1);
    }
    {
        using modint = chao::modint<chao::dynamic_modulus<int>>;
        modint a(1, std::in_place, 1 << 5);
        OUCHI_REQUIRE_EQUAL(a.get(), 1);

        a += a;
        OUCHI_REQUIRE_EQUAL(a.get(), 2);
        a = 3;
        a *= a.inv();
        OUCHI_REQUIRE_EQUAL(a.get(), 1);
    }
}

OUCHI_TEST_CASE(test_modint_2factor) {
    {
        using modint = chao::modint<chao::dynamic_modulus<int>>;
        modint a(1, std::in_place, 20);
        OUCHI_REQUIRE_EQUAL(a.get(), 1);

        a += a;
        OUCHI_REQUIRE_EQUAL(a.get(), 2);
        a = 3;
        a *= a.inv();
        OUCHI_REQUIRE_EQUAL(a.get(), 1);
    }
}

OUCHI_TEST_CASE(test_crt_modint) {
    {
        using modint = chao::modint<chao::dynamic_modulus<int>>;
        modint a(4, std::in_place, 15);
        modint b(8, std::in_place, 19);
        modint x = crt(std::vector<modint>{a, b});
        OUCHI_REQUIRE_EQUAL(x.get() % 15, 4);
        OUCHI_REQUIRE_EQUAL(x.get() % 19, 8);
        OUCHI_REQUIRE_EQUAL(x.mod.get_modulus(), 15 * 19);
    }
    {
        using modint = chao::modint<chao::dynamic_modulus<int>>;
        modint a(4, std::in_place, 15);
        modint b(8, std::in_place, 19);
        modint c(12, std::in_place, 23);
        modint x = crt(std::vector<modint>{a, b, c});
        OUCHI_REQUIRE_EQUAL(x.get() % 15, 4);
        OUCHI_REQUIRE_EQUAL(x.get() % 19, 8);
        OUCHI_REQUIRE_EQUAL(x.get() % 23, 12);
        OUCHI_REQUIRE_EQUAL(x.mod.get_modulus(), 15 * 19 * 23);
    }
    {
        using modint = chao::modint<chao::dynamic_modulus<int>>;
        modint a(4, std::in_place, 15);
        modint b(8, std::in_place, 19);
        modint c(12, std::in_place, 23);
        modint d(19, std::in_place, 29);
        modint x = crt(std::vector<modint>{a, b, c, d});
        OUCHI_REQUIRE_EQUAL(x.get() % 15, 4);
        OUCHI_REQUIRE_EQUAL(x.get() % 19, 8);
        OUCHI_REQUIRE_EQUAL(x.get() % 23, 12);
        OUCHI_REQUIRE_EQUAL(x.get() % 29, 19);
        OUCHI_REQUIRE_EQUAL(x.mod.get_modulus(), 15 * 19 * 23 * 29);
    }
    {
        using modint = chao::modint<chao::dynamic_modulus<int>>;
        modint a(2, std::in_place, 3);
        modint b(8, std::in_place, 19);
        modint c(12, std::in_place, 23);
        modint d(19, std::in_place, 29);
        modint e(3, std::in_place, 31);
        modint x = crt(std::vector<modint>{a, b, c, d, e});
        OUCHI_REQUIRE_EQUAL(x.get() % 3, 2);
        OUCHI_REQUIRE_EQUAL(x.get() % 19, 8);
        OUCHI_REQUIRE_EQUAL(x.get() % 23, 12);
        OUCHI_REQUIRE_EQUAL(x.get() % 29, 19);
        OUCHI_REQUIRE_EQUAL(x.get() % 31, 3);
        OUCHI_REQUIRE_EQUAL(x.mod.get_modulus(), 3 * 19 * 23 * 29 * 31);
    }
}
