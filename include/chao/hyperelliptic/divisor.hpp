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
hyperelliptic<T>::divisor& hyperelliptic<T>::divisor::operator+=(const divisor& d) {
    assert(this->prop_ == d.prop_ && this->prop_ != nullptr);
    auto [di, s1, s2, s3] = ex_gcd(this->u, d.u, this->v + d.v);
    polynomial<field_type> nu = this->u * d.u / (di^2);
    auto [l, t1, t2] = ex_gcd(di, nu);
    polynomial<field_type> nv = (t1*(s1*this->u*d.v + s2*d.u*this->v + s3 * (this->v * d.v + this->prop_->f())))/l % nu; 

    divisor r{this->prop_, std::move(nu), std::move(nv)};
    this->u = nu;
    this->v = nv;
    reduce();
    return *this;
}
template <detail::ff_expr T>
hyperelliptic<T>::divisor& hyperelliptic<T>::divisor::operator-=(const divisor& d) {
    return *this += -d;
}
template <detail::ff_expr T>
template <detail::expression I>
inline hyperelliptic<T>::divisor& hyperelliptic<T>::divisor::operator*=(I m) {
    auto expv = expr_to_entity(m);
    auto d = *this;
    *this = identity(this->prop_);
    while(expv) {
        if(expr_to_entity(expv & 1)) *this += d;
        d += d;
        expv >>= 1;
    }
    return *this;
}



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

namespace detail {

template<class D>
concept divisor_type = requires(D d) {
    d.reduce();
    d.prop_;
    d.u;
    d.v;
    typename D::field_type;
};

} // namespace detail

} // namespace chao

namespace std {

template <chao::detail::divisor_type D>
struct hash<D> {
    constexpr hash() = default;
    constexpr hash(const hash&) = default;
    constexpr hash(hash&&) = default;
    constexpr hash& operator=(const hash&) = default;
    constexpr hash& operator=(hash&&) = default;
    ~hash() = default;

    std::size_t operator()(const D& x) const noexcept {
        using field_type = D::field_type;
        constexpr int shift_width = 32;
        constexpr int shift_max = sizeof(std::size_t) * (CHAR_BIT / sizeof(char));
        constexpr int shift_mask = shift_max - 1;

        std::hash<chao::polynomial<field_type>> h;
        return h(x.u) ^ std::rotl(h(x.v), (shift_width & shift_mask));
    }
};

} // namespace std
