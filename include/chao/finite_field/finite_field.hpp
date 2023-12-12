#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <functional>
#include <optional>
#include <random>
#include <type_traits>
#include <utility>

#include "common.hpp"
#include "../group.hpp"
#include "../mp_int.hpp"
#include "../modint.hpp"
#include "../polynomial.hpp"

#include "../except_concept.hpp"

namespace chao {

template<class T>
concept field = requires(T t) {
    t = t + t;
    t = t - t;
    t = t * t;
    t = t / t;
};

/**
 * @brief 有限体を表現する型。拡大次数は2次以上。
 * @details PrimitivePolynomialは原始多項式の係数の列
 * たとえば、原始多項式としてa + bx^2 + cx^3を指定するなら
 * finite_field<P, a, b, c>と書く。
 * 原始多項式はmagmaで計算できる。(DefiningPolynomial, ConwayPolynomial)
 */
template<auto Characteristic, auto ...PrimitivePolynomial>
class finite_field : public detail::ff_property<Characteristic, PrimitivePolynomial...> {
public:
    using property_t = typename detail::ff_property<Characteristic, PrimitivePolynomial...>;
    using typename property_t::int_type;
    using typename property_t::underlying_type;
    using typename property_t::order_type;
    using typename property_t::repr_t;
    using property_t::characteristic;
    using property_t::degree;
    using property_t::primitive;
    using property_t::mul_table;
    using property_t::order;
    using field_type = finite_field;

    [[nodiscard]]
    static constexpr finite_field identity() noexcept {
        return finite_field(repr_t{underlying_type(1)});
    }
    [[nodiscard]]
    static constexpr finite_field zero() noexcept {
        return finite_field(repr_t{underlying_type(0)});
    }
    [[nodiscard]]
    static constexpr finite_field primitive_element() noexcept {
        // if constexpr (degree > 1)
        //     return finite_field(repr_t{underlying_type(0), underlying_type(1)});
        // else return finite_field{ underlying_type().primitive_root() };
        return finite_field{mul_table[1]};
    }
    [[nodiscard]]
    static constexpr finite_field  generator() noexcept {
        return primitive_element();
    }
    template<class Rnd, class RndAdp>
    [[nodiscard]]
    static auto random(Rnd&& rnd, RndAdp&& adaptor) noexcept
    -> std::enable_if_t<std::is_invocable_r_v<int_type, RndAdp, Rnd>, finite_field>
    {
        repr_t r{};
        for(auto& x : r) x = adaptor(rnd);
        return finite_field(r);
    }
    template<std::invocable<> Rnd>
    [[nodiscard]]
    static auto random(Rnd&& rnd) noexcept 
    -> std::enable_if_t<std::is_invocable_r_v<int_type, Rnd>, finite_field>
    {
        random_int_distributer<int_type> d(0, characteristic);
        return random(rnd, d);
    }
    [[nodiscard]]
    static finite_field random(std::optional<int> seed = std::nullopt) {
        if (!seed.has_value()) seed = std::random_device{}();
        random_int_generator<std::mt19937_64, int_type> rnd(*seed);
        return random(rnd, std::mt19937_64(*seed));
    }

    constexpr finite_field() = default;
    constexpr finite_field(finite_field&&) = default;
    constexpr finite_field(const finite_field&) = default;
    constexpr finite_field(int_type i)
        : representation_{underlying_type(i)}
    {}
    constexpr finite_field(const underlying_type& i)
        : representation_{i}
    {}
    template<int_except_for<int_type> Int>
    constexpr finite_field(Int&& value)
        : representation_{underlying_type(value)}
    {}

    constexpr explicit finite_field(const repr_t& expr)
        : representation_{expr}
    {}

    template<detail::ff_expr E>
    constexpr finite_field(const E& expr) {
        *this = expr;
    }
    constexpr explicit finite_field(group::zero_type)
        : finite_field(zero())
    {}
    constexpr explicit finite_field(group::id_type)
        : finite_field(identity())
    {}
    constexpr explicit finite_field(group::one_type)
        : finite_field(identity())
    {}

    [[nodiscard]]
    constexpr const finite_field& evaluate() const & noexcept {
        return *this;
    }
    constexpr void evaluate(finite_field& dest) const noexcept {
        dest = *this;
    }

    [[nodiscard]]
    constexpr const repr_t& get_representation() const & noexcept {
        return representation_;
    }

    [[nodiscard]]
    constexpr bool is_on_prime_field() const noexcept {
        constexpr underlying_type zero(int_type(0));
        bool result = true;
        for(std::size_t i = 1; i < degree && result; ++i) {
            result = result && !!(representation_[i] == zero);
        }
        return result;
    }

    [[nodiscard]]
    constexpr finite_field inv() const noexcept {
        /* Itoh-Tsujii inversion algorithm
         * https://en.wikipedia.org/wiki/Itoh%E2%80%93Tsujii_inversion_algorithm
         */
        constexpr order_type r1 = (order - 1)/(Characteristic - 1) - 1;
        // const finite_field a_r1 = bi_pow(*this, r1);
        const finite_field a_r1 = bi_pow(*this, r1);
        const finite_field a_r = a_r1 * *this;
        assert(a_r.is_on_prime_field());
        return a_r1 * finite_field(a_r.get_representation()[0].inv());
    }

    constexpr finite_field& operator=(const finite_field&) & noexcept = default;

    [[nodiscard]]
    constexpr finite_field operator-() const noexcept {
        repr_t minus;
        std::transform(representation_.begin(), representation_.end(),
                       minus.begin(), [](const underlying_type& x){return -x;});
        return finite_field(minus);
    }

    template<detail::ff_expr Expr>
    constexpr auto operator=(const Expr& src) & noexcept
    -> std::enable_if_t<is_same_field_v<finite_field, Expr>, finite_field&>
    {
        representation_ = src.evaluate().get_representation();
        return *this;
    }

    template<detail::ff_expr E>
    constexpr auto operator+=(const E& expr) & noexcept
    -> std::enable_if_t<is_same_field_v<E, finite_field>, finite_field&>
    {
        decltype(auto) src = expr.evaluate();
        for(std::size_t i = 0; i < degree; ++i) {
            representation_[i] += src.representation_[i];
        }
        return *this;
    }
    template<detail::ff_expr E>
    constexpr auto operator-=(const E& expr) & noexcept
    -> std::enable_if_t<is_same_field_v<E, finite_field>, finite_field&>
    {
        decltype(auto) src = expr.evaluate();
        for(std::size_t i = 0; i < degree; ++i) {
            representation_[i] -= src.representation_[i];
        }
        return *this;
    }

    // scalar multiplication
    template<detail::expression E>
    constexpr finite_field& operator*=(const E& expr) & noexcept {
        decltype(auto) src = expr_to_entity(expr);
        underlying_type multiplicand{src};
        for(std::size_t i = 0; i < degree; ++i) {
            representation_[i] *= multiplicand;
        }
        return *this;
    }
    constexpr finite_field& operator*=(const underlying_type& expr) & noexcept {
        for (auto i = 0u; i < degree; ++i) {
            representation_[i] *= expr;
        }
        return *this;
    }

    template<detail::ff_expr E>
    constexpr auto operator*=(const E& expr) & noexcept
    -> std::enable_if_t<is_same_field_v<E, finite_field>, finite_field&>
    {
        decltype(auto) src = expr.evaluate();
        const repr_t& org = this->get_representation();
        std::array<underlying_type, degree * 2 - 1> buf{};
        // 同次数はまとめて一度に掛け算したほうが安い? いつか直す。
        // 同次数まとめる場合は記憶領域必要なもののスカラー倍演算は減る。
        for(std::size_t i = 0; i < degree; ++i) {
            for(std::size_t j = 0; j < degree; ++j) {
                buf[i + j] += org[i] * src.get_representation()[j];
                // *this += coeff.get() * finite_field(mul_table[i + j]);
            }
        }
        // *this = finite_field::zero();
        std::fill(representation_.begin(), representation_.end(), underlying_type(0));
        for(auto i = 0u; auto& x : buf) {
            *this += x * finite_field(mul_table[i++]);
        }
        return *this;
    }

    template<detail::ff_expr E>
    constexpr auto operator/=(const E& expr) & noexcept
    -> std::enable_if_t<is_same_field_v<E, finite_field>, finite_field&>
    {
        return *this *= expr.evaluate().inv();
    }
    template<detail::expression I>
    constexpr finite_field operator^=(const I& exp) & noexcept {
        return *this = bi_pow(*this, exp);
    }


// private:
    alignas(16) repr_t representation_;
};

template<auto Characteristic, class PrimitivePolynomial>
struct gf;

template<auto Characteristic, auto ...PrimitivePolynomial>
struct gf<Characteristic, std::integer_sequence<std::common_type_t<decltype(PrimitivePolynomial)...>, PrimitivePolynomial...>>
: public finite_field<Characteristic, PrimitivePolynomial...>
{
    using field_type = finite_field<Characteristic, PrimitivePolynomial...>;
};

template<auto Characteristic, class P>
using gf_t = typename gf<Characteristic, P>::field_type;

template<detail::ff_expr E, detail::ff_expr F>
constexpr auto operator==(const E& l, const F& r) noexcept
-> std::enable_if_t<is_same_field_v<E, F>, bool>
{
    return l.evaluate().get_representation() == r.evaluate().get_representation();
}
template<detail::ff_expr E, detail::ff_expr F>
constexpr auto operator!=(const E& l, const F& r) noexcept 
-> std::enable_if_t<is_same_field_v<E, F>, bool>
{
    return !(l == r);
}

template<detail::expression E, detail::ff_expr F>
constexpr bool operator==(const E& l, const F& r) noexcept
{
    return
        r.evaluate().is_on_prime_field() &&
        r.evaluate().get_representation()[0].get() == expr_to_entity(l);
}
template<detail::expression E, detail::ff_expr F>
constexpr bool operator!=(const E& l, const F& r) noexcept
{
    return !(l == r);
}
template<detail::ff_expr F, detail::expression E>
constexpr bool operator==(const F& l, const E& r) noexcept
{
    return
        l.evaluate().is_on_prime_field() &&
        l.evaluate().get_representation()[0].get() == expr_to_entity(r);
}
template<detail::ff_expr F, detail::expression E>
constexpr bool operator!=(const F& l, const E& r) noexcept
{
    return !(l == r);
}
}

namespace std {

template<auto Characteristic, auto ...PrimitivePolynomial>
struct hash<chao::finite_field<Characteristic, PrimitivePolynomial...>> {
private:
    using argument_type = chao::finite_field<Characteristic, PrimitivePolynomial...>;
public:
    constexpr hash() = default;
    constexpr hash(const hash&) = default;
    constexpr hash(hash&&) = default;
    constexpr hash& operator=(const hash&) = default;
    constexpr hash& operator=(hash&&) = default;
    ~hash() = default;

    std::size_t operator()(const argument_type& x) const noexcept {
        constexpr int shift_width_per_degree = 3;
        constexpr int shift_max = sizeof(std::size_t) * (CHAR_BIT / sizeof(char));
        constexpr int shift_mask = shift_max - 1;
        std::size_t h = 0, b, sw = 0;

        for(const auto& c : x.get_representation()) {
            b = std::hash<typename argument_type::underlying_type>{}(c);
            h ^= std::rotl(b, sw & shift_mask);
            sw += shift_width_per_degree;
        }
        return h;
    }
};

}
