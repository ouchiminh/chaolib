#pragma once

#include "hyperelliptic.hpp"

namespace chao {

namespace detail{

template<ff_expr F>
using divisor = typename hyperelliptic<F>::divisor;

template<ff_expr F>
inline void cantor(divisor<F>& summand, const divisor<F>& addend) {
    using field_type = typename F::field_type;
    assert(summand.get_property() == addend.get_property() && summand.get_property() != nullptr);

    auto [di, s1, s2, s3] = ex_gcd(summand.u, addend.u, summand.v + addend.v);
    ::chao::polynomial<field_type> nu = summand.u * addend.u / (di^2);
    auto [l, t1, t2] = ex_gcd(di, nu);
    ::chao::polynomial<field_type> nv = (t1*(s1*summand.u*addend.v + s2*addend.u*summand.v + s3 * (summand.v * addend.v + summand.get_property()->f())))/l % nu; 

    summand.u = std::move(nu);
    summand.v = std::move(nv);
    summand.reduce();
    return;
}

} // namespace detail

template <detail::ff_expr T>
inline hyperelliptic<T>::divisor::divisor(const property* p)
    : divisor(p, group::id)
{}

template <detail::ff_expr T>
inline hyperelliptic<T>::divisor::divisor(const property* p, group::id_type)
    : prop_{p}
    , u{polynomial<field_type>{1}}
    , v{polynomial<field_type>{0}}
{}

template <detail::ff_expr T>
inline hyperelliptic<T>::divisor::divisor(const property* p, group::zero_type)
    : divisor(p, group::id)
{}

template<detail::ff_expr T>
inline hyperelliptic<T>::divisor::divisor(const property* p, const polynomial<field_type>& u, const polynomial<field_type>& v)
    : prop_{p}
    , u{u}
    , v{v}
{}

template <detail::ff_expr T>
inline hyperelliptic<T>::divisor::divisor(const property* p, polynomial<field_type> &&u, polynomial<field_type> &&v)
    : prop_{p}
    , u{std::move(u)}
    , v{std::move(v)}
{}

template <detail::ff_expr T>
hyperelliptic<T>::divisor& hyperelliptic<T>::divisor::operator+=(const divisor& d) {
    switch (this->prop_->genus()) {
        default:
            detail::cantor<T>(*this, d);
    }
    return *this;
}
template <detail::ff_expr T>
hyperelliptic<T>::divisor& hyperelliptic<T>::divisor::operator-=(const divisor& d) {
    return *this += -d;
}
template <detail::ff_expr T>
template <detail::expression I>
inline hyperelliptic<T>::divisor& hyperelliptic<T>::divisor::operator*=(const I& m) {
    decltype(auto) expv = expr_to_entity(m);
    auto d = std::move(*this);
    *this = divisor::identity(d.prop_);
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
        polynomial<field_type> ur = (f - (v * v)) / u;
        polynomial<field_type> vr = -v % ur;
        u = std::move(ur);
        v = std::move(vr);
    }
    u = u.to_monique();
}

template <detail::ff_expr T>
inline hyperelliptic<T>::divisor hyperelliptic<T>::divisor::identity(const property* p)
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
concept divisor_type = std::is_same_v<typename hyperelliptic<typename D::field_type>::divisor, D>;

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
        using field_type = typename D::field_type;
        constexpr int shift_width = 32;
        constexpr int shift_max = sizeof(std::size_t) * (CHAR_BIT / sizeof(char));
        constexpr int shift_mask = shift_max - 1;

        std::hash<chao::polynomial<field_type>> h;
        return h(x.u) ^ std::rotl(h(x.v), (shift_width & shift_mask));
    }
};

} // namespace std
