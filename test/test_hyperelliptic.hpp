#pragma once
#include <vector>
#include <iterator>

#include "chao/hyperelliptic.hpp"
#include "chao/finite_field.hpp"

OUCHI_TEST_CASE(test_point_construction) {
    using field_type = chao::finite_field<5, 3,3,0,1>;

    const chao::polynomial<field_type> x = chao::polynomial<field_type>::variable();
    chao::polynomial<field_type> f = (x^3) + field_type(2) * (x^2) + field_type(2) * x;
    chao::hyperelliptic<field_type> h(f);

    OUCHI_CHECK_NOTHROW((void)h.get_point(3,4,1));
    OUCHI_CHECK_NOTHROW((void)h.get_point(2,0,1));
    OUCHI_CHECK_THROW((void)h.get_point(1,2,1), std::runtime_error);
}

OUCHI_TEST_CASE(test_divisor_construction) {
    using field_type = chao::finite_field<5, 3,3,0,1>;

    const chao::polynomial<field_type> x = chao::polynomial<field_type>::variable();
    chao::polynomial<field_type> f = (x^3) + field_type(2) * (x^2) + field_type(2) * x;
    chao::hyperelliptic<field_type> h(f);

    auto p = h.get_point(3,4,1);
    auto d = p.get_divisor();
    OUCHI_REQUIRE_EQUAL(d.u(p.x), field_type(0));
    OUCHI_REQUIRE_EQUAL(d.v(p.x), p.y);
    OUCHI_REQUIRE_EQUAL(f % d.u, (d.v ^ 2) % d.u);
    OUCHI_REQUIRE_TRUE(d.v.degree() < d.u.degree());
}

OUCHI_TEST_CASE(test_divisor_addition) {
    using field_type = chao::finite_field<5, 3,3,0,1>;
    using divisor = typename chao::hyperelliptic<field_type>::divisor;

    const chao::polynomial<field_type> x = chao::polynomial<field_type>::variable();
    chao::polynomial<field_type> f = (x^3) + field_type(2) * (x^2) + field_type(2) * x;
    chao::hyperelliptic<field_type> h(f);

    auto p = h.get_point(3,4,1);
    auto q = h.get_point(2,0,1);

    auto d = p + q;
    OUCHI_REQUIRE_EQUAL(d.u, x + field_type(1));
    OUCHI_REQUIRE_EQUAL(d.v, 2);
    OUCHI_REQUIRE_EQUAL(f % d.u, (d.v ^ 2) % d.u);
    OUCHI_REQUIRE_TRUE(d.v.degree() < d.u.degree());

    d = d + p.get_divisor();
    OUCHI_REQUIRE_EQUAL(d.u, x);
    OUCHI_REQUIRE_EQUAL(d.v, 0);
    OUCHI_REQUIRE_EQUAL(f % d.u, (d.v ^ 2) % d.u);
    OUCHI_REQUIRE_TRUE(d.v.degree() < d.u.degree());

    d = p.get_divisor() + p.get_divisor() + p.get_divisor() + q.get_divisor();
    OUCHI_REQUIRE_EQUAL(d.u, x + 1);
    OUCHI_REQUIRE_EQUAL(d.v, 3);
    OUCHI_REQUIRE_EQUAL(f % d.u, (d.v ^ 2) % d.u);
    OUCHI_REQUIRE_TRUE(d.v.degree() < d.u.degree());

    OUCHI_REQUIRE_EQUAL(d + divisor::identity(h.get_property()), d);
}

OUCHI_TEST_CASE(test_divisor_reduction) {
    using field_type = chao::finite_field<3, 2,2,1>;

    const field_type a = field_type::primitive_element();
    const chao::polynomial<field_type> x = chao::polynomial<field_type>::variable();
    chao::polynomial<field_type> f = (x^5) + (x^3) + field_type(1);
    chao::hyperelliptic<field_type> h(f);

    auto d = h.get_divisor(
        (x^6) + (2 * a + (2))*(x^5) + (2)*a*(x^4) + a*(x^2) + x + a + (field_type)1,
        2*a*(x^5) + (2*a+2)*(x^4) + a*(x^2) + x + a + (field_type)1
    );
    d.reduce();

    OUCHI_REQUIRE_EQUAL(d.u, (x^2) + (2*a+2)*x + a + (field_type)2);
    OUCHI_REQUIRE_EQUAL(d.v, field_type(2)*x+2*a+2);
}

OUCHI_TEST_CASE(test_divisor_to_points) {
    using field_type = chao::finite_field<37LL, 2, 1>;
    using gf = field_type;
    const chao::polynomial<field_type> x = chao::polynomial<field_type>::variable();
    chao::polynomial<field_type> f = (x^7) + gf(8)*(x^6) + gf(20)*(x^5) + gf(7)*(x^4) + gf(10)*(x^3) + gf(6)*(x^2) + gf(16)*x + gf(26);
    chao::hyperelliptic<field_type> h(f);

    std::vector<chao::hyperelliptic<field_type>::point> points;
    auto itr = std::back_inserter(points);
    *itr++ = h.get_point(7, 1, 1);
    *itr++ = h.get_point(23, 9, 1);
    *itr++ = h.get_point(6, 13, 1);

    auto d = points[0].get_divisor() + points[1].get_divisor() + points[2].get_divisor();

    OUCHI_REQUIRE_TRUE(d.is_proper());
    OUCHI_REQUIRE_EQUAL(d.u.degree(), 3);

    d.points(std::back_inserter(points));
    OUCHI_REQUIRE_EQUAL(points.size(), 6u);
    for(int i = 0; i < 3; ++i) {
        OUCHI_REQUIRE_TRUE(std::find(points.begin() + 3, points.end(), points[i]) != points.end());
    }
}
