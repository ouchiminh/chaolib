#pragma once

#include "chao/hyperelliptic.hpp"
#include "chao/finite_field.hpp"

OUCHI_TEST_CASE(test_point_construction) {
    using field_type = chao::finite_field<5, 3,3,0,1>;

    const chao::polynomial<field_type> x = chao::polynomial<field_type>::variable();
    chao::polynomial<field_type> f = (x^3) + field_type(2) * (x^2) + field_type(2) * x;
    chao::hyperelliptic<field_type> h(f);

    OUCHI_CHECK_NOTHROW(h.get_point(3,4,1));
    OUCHI_CHECK_NOTHROW(h.get_point(2,0,1));
}

OUCHI_TEST_CASE(test_point_addition) {
    using field_type = chao::finite_field<5, 3,3,0,1>;

    const chao::polynomial<field_type> x = chao::polynomial<field_type>::variable();
    chao::polynomial<field_type> f = (x^3) + field_type(2) * (x^2) + field_type(2) * x;
    chao::hyperelliptic<field_type> h(f);

    auto p = h.get_point(3,4,1);
    auto q = h.get_point(2,0,1);
    p + q;
}
