#pragma once

#include "../finite_field.hpp"
#include "../mp_int.hpp"
#include "../polynomial.hpp"

namespace chao {

template<ff_expr T>
class hyperelliptic {
public:
    using field_type = typename T::field_type;

    hyperelliptic() = default;
    hyperelliptic(const hyperelliptic&) = default;
    hyperelliptic(hyperelliptic&&) = default;

    hyperelliptic& operator=(const hyperelliptic&) & = default;
    hyperelliptic& operator=(hyperelliptic&&) & = default;

    explicit hyperelliptic(const polynomial<field_type>& f)
        : f_{f}
    {}
    explicit hyperelliptic(polynomial<field_type>&& f)
        : f_{std::move(f)}
    {}

    struct property{
        polynomial<field_type> defining_equation;
    }

    struct point{
        field_type x, y, z;
    };
    struct divisor {
        polynomial<field_type> u, v;
    };
private:

    polynomial<field_type> f_;

};

}
