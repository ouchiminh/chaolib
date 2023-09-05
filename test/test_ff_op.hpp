#pragma once
#include <iostream>
#include <random>
#include <unordered_set>
#include "ouchitest/ouchitest.hpp"

#include "chao/modint.hpp"

#include "chao/finite_field.hpp"
#include "chao/group.hpp"

OUCHI_TEST_CASE(test_ff_order) {
    {
        using gf5_3 = chao::finite_field<5, 1,1,0,1>;
        OUCHI_REQUIRE_EQUAL(gf5_3::order, 125u);
        OUCHI_REQUIRE_EQUAL(gf5_3::degree, 3u);
    }
    {
        using namespace chao::literals;
        using gf5_3 = chao::finite_field<5_i128, 1_i128,1_i128,0_i128,1_i128>;
        OUCHI_REQUIRE_EQUAL(gf5_3::order, 125u);
    }
}

OUCHI_TEST_CASE(test_ff_xmul) {
    using mod5 = chao::modint<chao::mod<5>>;
    auto p = chao::detail::template calc_mul_table<mod5, 1,1,0,1>();
    std::array<mod5, 4> a{mod5(4),mod5(4),mod5(0),mod5(0)};
    for(int i = 0; i < 4; ++i) {
        OUCHI_CHECK_EQUAL(p[3][i].get(), a[i].get());
    }
}


OUCHI_TEST_CASE(test_ff_addition) {
    using gf5_3 = chao::finite_field<5, 1,1,0,1>;
    gf5_3 a = gf5_3::zero(), b = gf5_3::identity();
    a += b;
    OUCHI_REQUIRE_EQUAL(a, gf5_3::identity());
    b += gf5_3::zero();
    OUCHI_REQUIRE_EQUAL(b, gf5_3::identity());
}

OUCHI_TEST_CASE(test_ff_addition_op) {
    using gf5_3 = chao::finite_field<5, 1,1,0,1>;
    gf5_3 a = gf5_3::zero(), b = gf5_3::identity(), c;

    c = a + b;

    OUCHI_REQUIRE_EQUAL(c, gf5_3::identity());
}

OUCHI_TEST_CASE(test_ff_mul_op) {
    {
        using gf5_3 = chao::finite_field<5, 1,1,0,1>;
        using modint = gf5_3::underlying_type;

        for(int i = 1; i < 125; ++i) {
            int j = i;
            gf5_3::repr_t repr{modint(j % 5), modint(j / 5 % 5), modint(j / 25 % 5)};
            const gf5_3 a(repr);
            gf5_3 b(1);
            b *= a;
            OUCHI_REQUIRE_EQUAL(b, a);
            for(int k = 0; k < 123; ++k) {
                b *= a;
            }
            OUCHI_CHECK_EQUAL(b, gf5_3(1));
            b *= a;
            OUCHI_REQUIRE_EQUAL(b, a);
            OUCHI_REQUIRE_EQUAL(chao::bi_pow(a, 125u), a);
            OUCHI_REQUIRE_EQUAL(chao::bi_pow(a, 124u), gf5_3::identity());
            OUCHI_REQUIRE_EQUAL(chao::bi_pow(a, 5), frobenius(a));
        }
    }
    // {
    //     using gf = chao::finite_field<181, 179,6,0,1>;
    //     std::unordered_set<gf> s;
    //     gf x{chao::group::one}, g = gf::generator();

    //     for(gf::order_type i = 0; i < gf::order - 1; ++i) {
    //         OUCHI_REQUIRE_TRUE(!s.contains(x));
    //         s.insert(x);
    //         x *= g;
    //     }
    //     OUCHI_REQUIRE_EQUAL(x, gf::identity());
    // }
}

OUCHI_TEST_CASE(test_ff_power) {
    using gf = chao::finite_field<181, 179,6,0,1>;
    gf g = gf::generator();
    OUCHI_REQUIRE_EQUAL(bi_pow(g, 15), 68 * (g*g) + 64 * g + 44);
    OUCHI_REQUIRE_EQUAL(bi_pow(g, 8), 150*(g*g) + 35 * (g) + 133);
    auto r8 = 150*(g*g) + 35 * (g) + 133;
    OUCHI_REQUIRE_EQUAL(r8 * r8,  64 * (g*g) + 179 * g + 136);
    auto r16 = r8 * r8;
    OUCHI_REQUIRE_EQUAL(r16,  64 * (g*g) + 179 * g + 136);
    r16 = r8;
    OUCHI_REQUIRE_EQUAL(r16 *= r16,  64 * (g*g) + 179 * g + 136);

    {
        gf base = g;
        int expv = 16;
        gf ret(1);
        while(expv) {
            if(expv & 1) {
                OUCHI_REQUIRE_EQUAL(base, 64 * (g*g) + 179 * g + 136);
                ret *= base;
            }
            if(expv == 0b10) {
                OUCHI_REQUIRE_EQUAL(base, r8);
                OUCHI_REQUIRE_EQUAL(base.get_representation(), r8.get_representation());
            }
            base *= base;
            if(expv == 0b10) {
                OUCHI_REQUIRE_EQUAL(base.get_representation().back().mrep_, r16.get_representation().back().mrep_);
                OUCHI_REQUIRE_EQUAL(base, r16);
            }
            expv >>= 1;
        }
    }

    OUCHI_REQUIRE_EQUAL(bi_pow(g, 16), g * (68 * (g*g) + 64 * g + 44));
    OUCHI_REQUIRE_EQUAL(bi_pow(g, 16), 64 * (g*g) + 179 * g + 136);
}

OUCHI_TEST_CASE(test_ff_inv) {
    using gf5_3 = chao::finite_field<5, 1,1,0,1>;
    using modint = gf5_3::underlying_type;

    for(int i = 1; i < 125; ++i) {
        int j = i;
        gf5_3::repr_t repr{modint(j % 5), modint(j / 5 % 5), modint(j / 25 % 5)};
        const gf5_3 a(repr);
        gf5_3 b = a.inv();
        OUCHI_REQUIRE_EQUAL((a*b).evaluate(), gf5_3::identity());
    }
}

OUCHI_TEST_CASE(test_ff_mp_int) {
    using namespace chao::literals;
    using gf5_3 = chao::finite_field<5_i128, 1_i128,1_i128,0_i128,1_i128>;
    using modint = gf5_3::underlying_type;

    for(int i = 1; i < 125; ++i) {
        int j = i;
        gf5_3::repr_t repr{modint(j % 5), modint(j / 5 % 5), modint(j / 25 % 5)};
        const gf5_3 a(repr);
        gf5_3 b = a.inv();
        OUCHI_REQUIRE_EQUAL((a*b).evaluate(), gf5_3::identity());
    }
}

OUCHI_TEST_CASE(test_ff_primitive) {
    using namespace chao::literals;
    using gf3_4 = chao::finite_field<3, 2,1,0,0,1>;

    auto p = gf3_4::primitive_element();
    gf3_4 a(1);
    for(unsigned i = 1; i < chao::expr_to_entity(gf3_4::order - 1); ++i) {
        a *= p;
        OUCHI_REQUIRE_TRUE(a != gf3_4::identity());
    }
}

OUCHI_TEST_CASE(test_ff_identity) {
    using namespace chao::literals;
    using gf3_4 = chao::finite_field<3, 2,1,0,0,1>;

    gf3_4 a = gf3_4::random(std::random_device{});
    OUCHI_REQUIRE_EQUAL(a + chao::group::zero, a);
    OUCHI_REQUIRE_EQUAL(a * chao::group::id, a);
}