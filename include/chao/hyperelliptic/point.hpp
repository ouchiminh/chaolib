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
    if (y * y != prop_->f()(x)) throw std::runtime_error("point is not on the curve:(" + to_string(x) + ":" + to_string(y) + ":" + to_string(z) + ")");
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

namespace detail {

template<class P>
concept point_type = std::is_same_v<typename hyperelliptic<typename P::field_type, typename P::length_designater>::point, P>;

} // namespace detail

 }// namespace chao

namespace std {

template<chao::detail::point_type P>
struct hash<P> {
    constexpr hash() = default;
    constexpr hash(const hash&) = default;
    constexpr hash(hash&&) = default;
    constexpr hash& operator=(const hash&) = default;
    constexpr hash& operator=(hash&&) = default;
    ~hash() = default;

    std::size_t operator()(const P& p) const noexcept {
        using field_type = typename P::field_type;
        static constexpr int shift_width = sizeof(std::size_t) * 8 / 3;
        std::hash<field_type> h;
        return h(p.x) ^ std::rotl(h(p.y), shift_width) ^ std::rotl(h(p.z), shift_width * 2);
    }
};

}
