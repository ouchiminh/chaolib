#pragma once

#include "hyperelliptic.hpp"

namespace chao {
template <detail::ff_expr T>
inline hyperelliptic<T>::divisor::divisor(const std::shared_ptr<property> &p)
    : divisor(p, group::id)
{}

template <detail::ff_expr T>
inline hyperelliptic<T>::divisor::divisor(const std::shared_ptr<property> &p, group::id_type)
    : prop_{p}
    , u{polynomial<field_type>{1}}
    , v{polynomial<field_type>{0}}
{}

template <detail::ff_expr T>
inline hyperelliptic<T>::divisor::divisor(const std::shared_ptr<property> &p, group::zero_type)
    : divisor(p, group::id)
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
        polynomial<field_type> vr = -v % ur;
        u = std::move(ur);
        v = std::move(vr);
    }
    u = u.to_monique();
}

template <detail::ff_expr T>
inline hyperelliptic<T>::divisor hyperelliptic<T>::divisor::identity(const std::shared_ptr<property>& p)
{
    return divisor(p, group::id);
}

template <detail::ff_expr T>
inline hyperelliptic<T>::divisor hyperelliptic<T>::divisor::operator-() const
{
    return {prop_, u, -v}; 
}

} // namespace chao
