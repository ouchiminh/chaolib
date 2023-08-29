#pragma once

#include <cassert>
#include <stdexcept>

#include "../polynomial.hpp"
#include "hyperelliptic.hpp"

namespace chao {

template<detail::ff_expr T>
hyperelliptic<T>::point::point(const std::shared_ptr<typename hyperelliptic<T>::property>& p)
    : prop_{p}
{}

template<detail::ff_expr T>
hyperelliptic<T>::point::point(const std::shared_ptr<typename hyperelliptic<T>::property>& p, const T& x, const T& y, const T& z)
    : prop_{p}
    , x{x}
    , y{y}
    , z{z}
{
    if (y * y != prop_->defining_equation(x)) throw std::runtime_error("point is not on the curve");
}

template <detail::ff_expr T>
inline hyperelliptic<T>::point::operator divisor() const
{
    static const polynomial<field_type> x = polynomial<field_type>::variable();
    polynomial<field_type> u, v;
    u = x - this->x;
    v = this->y;
    return hyperelliptic<T>::divisor{this->prop_, std::move(u), std::move(v)};
}

template <detail::ff_expr T>
inline hyperelliptic<T>::divisor hyperelliptic<T>::point::get_divisor() const
{
    return (divisor)*this;
}

template <detail::ff_expr T>
inline hyperelliptic<T>::point hyperelliptic<T>::point::operator-() const
 {
    return {prop_, x, -y, z};
 }

 }// namespace chao
