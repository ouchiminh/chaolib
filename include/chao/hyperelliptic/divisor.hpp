#pragma once

#include "hyperelliptic.hpp"

namespace chao {
template <detail::ff_expr T>
inline hyperelliptic<T>::divisor::divisor(const std::shared_ptr<typename hyperelliptic<T>::property> &p)
    : prop_{p}
{}

template<detail::ff_expr T>
inline hyperelliptic<T>::divisor::divisor(const std::shared_ptr<typename hyperelliptic<T>::property>& p, const polynomial<field_type>& u, const polynomial<field_type>& v)
    : prop_{p}
    , u{u}
    , v{v}
{}

template <detail::ff_expr T>
inline hyperelliptic<T>::divisor::divisor(const std::shared_ptr<property> &p, polynomial<field_type> &&u, polynomial<field_type> &&v)
    : prop_{p}
    , u{std::move(u)}
    , v{std::move(v)}
{}

template <detail::ff_expr T>
inline void hyperelliptic<T>::divisor::reduce()
{
    const auto& f = prop_->f();
    int g = prop_->genus();
    while(u.degree() > g) {
        polynomial<field_type> ur = (f - (v ^ 2)) / u;
        ur = ur.to_monique();
        polynomial<field_type> vr = -v % ur;
        u = std::move(ur);
        v = std::move(vr);
    }
}

template <detail::ff_expr T>
inline hyperelliptic<T>::divisor hyperelliptic<T>::divisor::identity() const
{
    return {prop_, polynomial<field_type>{1}, polynomial<field_type>{0}};
}

template <detail::ff_expr T>
inline hyperelliptic<T>::divisor hyperelliptic<T>::divisor::operator-() const
{
    return {prop_, u, -v}; 
}

} // namespace chao
