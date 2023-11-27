#pragma once
#include <concepts>
#include <iterator>
#include <type_traits>

#include "../polynomial/fact.hpp"
#include "hyperelliptic.hpp"
#include "../mp_int.hpp"

namespace chao {

namespace detail{

template<ff_expr F, class L>
using divisor = typename hyperelliptic<F, L>::divisor;

template<ff_expr F, class L>
inline void g1_add(divisor<F, L>& summand, const divisor<F, L>& addend) {
    // assert that genus is 1
    assert(summand.get_property() == addend.get_property() && summand.get_property() != nullptr);
    assert(summand.get_property()->genus() == 1);
    assert (summand.get_property()->f().degree() == 3 && summand.get_property()->f()[2] == 0);
    // assert that reduced.
    assert(summand.u.degree() <= summand.get_property()->genus());
    assert(addend.u.degree() <= addend.get_property()->genus());
    // if it is identity, return the other
    if (summand == divisor<F, L>::identity(summand.get_property())) {
        summand = addend;
        return;
    }
    if (addend == divisor<F, L>::identity(summand.get_property())) {
        return;
    }

    const auto x1 = summand.u[0], &y1 = summand.v[0];
    const auto &x2 = addend.u[0], &y2 = addend.v[0];
    F m;
    if (summand == addend) {
        // m = 3 * (x1 ^ 2) + summand.get_property()->f()[1];
        m = summand.get_property()->f().diff()(x1);
    } else if (y1 == y2) {
        summand = divisor<F, L>::identity(summand.get_property());
        return;
    }
    else m = (y2-y1) / (x2-x1);
    summand.u.get_poly().assign_at(0, m * m - x1 - x2);
    summand.v.get_poly().assign_at(0, m * (x1 - summand.u[0]) - y1);
    return;
}

template<ff_expr F, class L>
inline void cantor(divisor<F, L>& summand, const divisor<F, L>& addend) {
    using field_type = typename F::field_type;
    assert(summand.get_property() == addend.get_property() && summand.get_property() != nullptr);

    auto [di, s1, s2, s3] = ex_gcd(summand.u, addend.u, summand.v + addend.v);
    ::chao::polynomial<field_type, L> nu = summand.u * addend.u / (di^2);
    auto [l, t1, t2] = ex_gcd(di, nu);
    ::chao::polynomial<field_type, L> nv = (t1*(s1*summand.u*addend.v + s2*addend.u*summand.v + s3 * (summand.v * addend.v + summand.get_property()->f())))/l % nu; 

    summand.u = std::move(nu);
    summand.v = std::move(nv);
    summand.reduce();
    return;
}

} // namespace detail

template<detail::ff_expr F, class L>
inline hyperelliptic<F, L>::divisor::divisor(const property* p)
    : divisor(p, group::id)
{}

template<detail::ff_expr F, class L>
inline hyperelliptic<F, L>::divisor::divisor(const property* p, group::id_type)
    : prop_{p}
    , u((field_type)1)
    , v((field_type)0)
{}

template<detail::ff_expr F, class L>
inline hyperelliptic<F, L>::divisor::divisor(const property* p, group::zero_type)
    : divisor(p, group::id)
{}

template<detail::ff_expr F, class L>
template<class M>
inline hyperelliptic<F, L>::divisor::divisor(const property* p, const polynomial<field_type, M>& u, const polynomial<field_type, M>& v)
    : prop_{p}
    , u(u)
    , v(v)
{}

template<detail::ff_expr F, class L>
template<class M>
inline hyperelliptic<F, L>::divisor::divisor(const property* p, polynomial<field_type, M> &&u, polynomial<field_type, M> &&v)
    : prop_{p}
    , u(std::move(u))
    , v(std::move(v))
{}

template <detail::ff_expr T, class L>
template <std::output_iterator<typename hyperelliptic<T, L>::point> OutputItr>
inline void hyperelliptic<T, L>::divisor::points(OutputItr &&out) const
{
    // factorize u
    std::list<std::pair<polynomial<field_type, L>, int>> factors = factorize(u);
    // for each factor f, find a root r of f and let y be v(r).
    // then (r, y) is a point of the divisor.
    for (const auto &[f, m] : factors) {
        field_type r = f(field_type::zero());
        assert(f.degree() == 1);
        while(m--)
            *out++ = point(get_property(), r, v(r));
    }
}

template<detail::ff_expr F, class L>
inline hyperelliptic<F, L>::divisor& hyperelliptic<F, L>::divisor::operator+=(const divisor& d) {
    assert(*(d.get_property()) == *prop_);
    switch (this->prop_->genus()) {
        // case 1:
        //     detail::g1_add<F, L>(*this, d);
        //     break;
        default:
            detail::cantor<F, L>(*this, d);
    }
    return *this;
}
template<detail::ff_expr F, class L>
inline hyperelliptic<F, L>::divisor& hyperelliptic<F, L>::divisor::operator-=(const divisor& d) {
    return *this += -d;
}
// template<detail::ff_expr F, class L>
// template<detail::expression I>
// inline hyperelliptic<F, L>::divisor& hyperelliptic<F, L>::divisor::operator*=(const I& m) {
//     decltype(auto) expv = expr_to_entity(m);
//     auto d = std::move(*this);
//     *this = divisor::identity(d.prop_);
//     while(expv) {
//         if(expr_to_entity(expv & 1)) *this += d;
//         d += d;
//         expv >>= 1;
//     }
//     return *this;
// }

template<detail::ff_expr F, class L>
inline void hyperelliptic<F, L>::divisor::reduce()
{
    const auto& f = prop_->f();
    int g = prop_->genus();
    while(u.degree() > g) {
        polynomial<field_type, L> ur = (f - (v * v)) / u;
        polynomial<field_type, L> vr = -v % ur;
        u = std::move(ur);
        v = std::move(vr);
    }
    u = u.to_monique();
}

template<detail::ff_expr F, class L>
inline hyperelliptic<F, L>::divisor hyperelliptic<F, L>::divisor::identity(const property* p)
{
    return divisor(p, group::id);
}

template <detail::ff_expr T, class L>
inline bool hyperelliptic<T, L>::divisor::is_proper() const noexcept
{
    const auto& f = prop_->defining_equation;
    return v.degree() < u.degree() && (f%d.u) == (d.v^2)%d.u;
}


template <detail::ff_expr F, class L>
inline hyperelliptic<F, L>::divisor hyperelliptic<F, L>::divisor::operator-() const
{
    return {prop_, u, -v}; 
}

namespace detail {

template<class D>
concept divisor_type = std::is_same_v<typename hyperelliptic<typename D::field_type, typename D::length_designater>::divisor, D>;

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
        using index_designater = typename D::length_designater;
        constexpr int shift_width = 32;
        constexpr int shift_max = sizeof(std::size_t) * (CHAR_BIT / sizeof(char));
        constexpr int shift_mask = shift_max - 1;

        std::hash<chao::polynomial<field_type, index_designater>> h;
        return h(x.u) ^ std::rotl(h(x.v), (shift_width & shift_mask));
    }
};

} // namespace std
