#pragma once

#include "hyperelliptic.hpp"

namespace chao {
template <detail::ff_expr T>
inline hyperelliptic<T>::divisor::divisor(const std::shared_ptr<typename hyperelliptic<T>::property> &p)
    : prop_{p}
{}

template<detail::ff_expr T>
inline chao::hyperelliptic<T>::divisor::divisor(const std::shared_ptr<typename hyperelliptic<T>::property>& p, const polynomial<field_type>& u, const polynomial<field_type>& v)
    : prop_{p}
    , u{u}
    , v{v}
{}

}
