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

} // namespace chao
