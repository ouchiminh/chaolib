#pragma once
#include <ostream>
#include <istream>

#include "hyperelliptic.hpp"
#include "divisor.hpp"
#include "point.hpp"

namespace chao {

template<detail::point_type P>
std::ostream& operator<<(std::ostream& os, const P& p)
{
    os << "(" << p.x << "," << p.y << ',' << p.z << ")";
    return os;
}

template<detail::divisor_type D>
std::ostream& operator<<(std::ostream& os, const D& d)
{
    os << d.u << " " << d.v;
    return os;
}

template<detail::ff_expr F, class L>
std::ostream& operator<<(std::ostream& os, const hyperelliptic<F, L>& h)
{
    os << "Hyperelliptic curve defined " << h.get_property()->f()
        << " over " << "GF(" << F::characteristic << "^" << F::degree << ")";
    return os;
}

template<detail::divisor_type D>
std::istream& operator>> (std::istream& is, D& d) {
    is >> d.u >> d.v;
    return is;
}

} // namespace chao
