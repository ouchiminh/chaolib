#pragma once

#include <cassert>
#include <stdexcept>

#include "../polynomial.hpp"
#include "hyperelliptic.hpp"

namespace chao {

template<detail::ff_expr T, class L>
hyperelliptic<T, L>::point::point(const property* p)
    : prop_{p}
{}

template<detail::ff_expr T, class L>
hyperelliptic<T, L>::point::point(const property* p, const T& x, const T& y, const T& z)
    : prop_{p}
    , x{x}
    , y{y}
    , z{z}
{
    if (y * y != prop_->f()(x)) throw std::runtime_error("point is not on the curve");
}

template<detail::ff_expr T, class L>
inline hyperelliptic<T, L>::point::operator divisor() const
{
    static const polynomial<field_type> x = polynomial<field_type>::variable();
    polynomial<field_type> u, v;
    u = x - this->x;
    v = this->y;
    return hyperelliptic<T, L>::divisor{this->prop_, std::move(u), std::move(v)};
}

template<detail::ff_expr T, class L>
inline hyperelliptic<T, L>::divisor hyperelliptic<T, L>::point::get_divisor() const
{
    return (divisor)*this;
}

template<detail::ff_expr T, class L>
inline hyperelliptic<T, L>::point hyperelliptic<T, L>::point::operator-() const
 {
    return {prop_, x, -y, z};
 }

 }// namespace chao
