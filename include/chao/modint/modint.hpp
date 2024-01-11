#pragma once
#include <cassert>
#include <functional>
#include <random>
#include <type_traits>
#include <utility>

#include "../except_concept.hpp"
#include "../mp_int.hpp"
#include "modulus.hpp"
#include "../group.hpp"

namespace chao{

namespace detail {

struct mod_expr_base{};

template<class E>
concept mod_expr = std::is_base_of_v<mod_expr_base, std::remove_cvref_t<E>> || std::is_integral_v<std::remove_cvref_t<E>>;
template<class E>
concept derived_mod_expr = std::is_base_of_v<mod_expr_base, std::remove_cvref_t<E>>;

} // namespace detail



template<class Mod>
class modint : public detail::mod_expr_base {
public:
    template<class M>
    friend class modint;
    using mod_type = std::remove_cvref_t<Mod>;
    using int_type = typename mod_type::int_type;
    static constexpr unsigned int bit_length = mod_type::bit_length;
    mod_type mod;

    constexpr modint() = default;
    constexpr explicit modint(const int_type& value, const Mod & m = Mod{}) noexcept
        : mod{m}
        , mrep_(m.montgomery_representation(mod_abs(value, m.get_modulus())))
    {}
    constexpr explicit modint(const Mod& m) noexcept
        : mod{m}
        , mrep_(0)
    {}
    template<class ...Args>
    constexpr explicit modint(const int_type& value, std::in_place_t, Args&& ...args) noexcept
        : mod{std::forward<Args>(args)...}
        , mrep_(mod.montgomery_representation(mod_abs(value, mod.get_modulus())))
    {}

    template<int_except_for<int_type> Int>
    constexpr explicit modint(Int&& value, const Mod& m = Mod{}) noexcept
        : mod{m}
        , mrep_(m.montgomery_representation(mod_abs<int_type>(value, m.get_modulus())))
    {}

    template<detail::derived_mod_expr E>
    constexpr modint(E&& expr) {
        *this = expr;
    }

    constexpr explicit operator int_type() const noexcept {
        return mod.montgomery_reduction(mrep_);
    }
    constexpr int_type get() const noexcept {
        assert(mod);
        return (int_type)*this;
    }

    template<class M>
    constexpr void evaluate(modint<M>& dest) const noexcept {
        static_assert(detail::is_compatible_v<mod_type, M> != compatibility::incompatible);
        dest.mrep_ = mrep_;
        dest.mod = mod;
    }
    constexpr const modint& evaluate() const noexcept { return *this; }

    constexpr modint operator-() const noexcept {
        modint minus(mod.get_modulus(), mod);
        return minus -= *this;
    }

    template<detail::derived_mod_expr E>
    constexpr modint& operator=(E&& expr) & noexcept {
        expr.evaluate(*this);
        return *this;
    }
    constexpr modint& operator=(const int_type& value) & noexcept {
        mrep_ = mod.montgomery_representation(value);
        return *this;
    }
    constexpr modint& operator=(group::id_type) & noexcept {
        mrep_ = 1;
        return *this;
    }

    template<detail::derived_mod_expr E>
    constexpr modint& operator+=(E&& expr) & noexcept {
        assert(expr.mod && mod.compatible_with(expr.mod) == compatibility::compatible);
        mrep_ += expr.evaluate().mrep_;
        shorten();
        return *this;
    }
    template<detail::expression E>
    constexpr modint& operator+=(E&& expr) & noexcept {
        mrep_ += mod.montgomery_representation((int_type)expr_to_entity(expr));
        shorten();
        return *this;
    }
    template<detail::derived_mod_expr E>
    constexpr modint& operator-=(E&& expr) & noexcept {
        assert(expr.mod && mod.compatible_with(expr.mod) == compatibility::compatible);
        mrep_ -= expr.evaluate().mrep_;
        shorten();
        return *this;
    }
    template<detail::expression E>
    constexpr modint& operator-=(E&& expr) & noexcept {
        mrep_ -= mod.montgomery_representation((int_type)expr_to_entity(expr));
        shorten();
        return *this;
    }
    // scalar multiplication
    template<detail::expression E>
    constexpr modint& operator*=(E&& expr) & noexcept {
        mrep_ *= mod.montgomery_representation((int_type)expr_to_entity(expr));
        mrep_ = mod.montgomery_reduction(mrep_);
        shorten();
        return *this;
    }
    template<detail::derived_mod_expr E>
    constexpr modint& operator*=(E&& expr) & noexcept {
        assert(expr.mod && mod.compatible_with(expr.mod) == compatibility::compatible);
        mrep_ *= expr.evaluate().mrep_;
        mrep_ = mod.montgomery_reduction(mrep_);
        shorten();
        return *this;
    }
    template<detail::derived_mod_expr E>
    constexpr modint& operator/=(E&& expr) & noexcept {
        assert(expr.mod && mod.compatible_with(expr.mod) == compatibility::compatible);
        *this *= expr.evaluate().inv();
        return *this;
    }
    template<detail::expression E>
    constexpr modint& operator/=(E&& expr) & noexcept {
        modint r{expr_to_entity(expr), mod};
        *this *= r.inv();
        return *this;
    }
    [[nodiscard]]
    constexpr modint inv() const noexcept {
        modint r{mod};
        auto [d, x, y] = ex_gcd(get(), mod.get_modulus());
        assert(d == 1);
        r = x;
        return r;
    }
    [[nodiscard]]
    modint primitive_root() const noexcept {
        random_int_generator<std::mt19937_64, int_type> rnd;
        // mod p 剰余群の元を乱択し、p - 1の約数乗で単位元にならないことを確認する。
        // 原始根を求める簡単な方法は知られていない。(https://pc1.math.gakushuin.ac.jp/~shin/html-files/Algebra_Introduction/2012/10.pdf)
        if (mod.get_modulus() == 2) return modint(int_type(1), mod);
        else if (mod.get_modulus() == 3) return modint(int_type(2), mod);

        bool is_pr = true;
        const int_type ord = mod.get_modulus() - 1;
        modint e(2, mod);
        do {
            int_type trial = 2;
            int_type dual = ord / trial;
            is_pr = true;
            e = rnd();
            while(is_pr && trial <= dual) {
                if (expr_to_entity(ord - trial * dual) == 0){
                    is_pr = is_pr && e.get() != 0 && bi_pow(e, trial).get() != 1 && bi_pow(e, dual).get() != 1;
                }
                trial += 1;
                dual = ord / trial;
            }
        } while(!is_pr);
        return e;
    }
    static group::id_type identity() {return group::identity;}
// private:
    constexpr void shorten() noexcept {
        if (mrep_ >= mod.get_modulus()) mrep_ -= mod.get_modulus();
        else if (mrep_ < 0) mrep_ += mod.get_modulus();
        // mrep_ = mod.montgomery_representation(mod.montgomery_reduction(mrep_));
    }
    int_type mrep_;
};

template<class Mod>
modint(const chao::mp_int<sign::mp_signed, std::remove_cvref_t<Mod>::bit_length>&, const Mod &)
->modint<std::remove_cvref_t<Mod>>;

template<detail::derived_mod_expr E>
modint(E&&)
->modint<typename std::remove_cvref_t<E>::mod_type>;


template<detail::derived_mod_expr E, detail::derived_mod_expr F>
constexpr auto operator==(const E& l, const F& r) noexcept
-> std::enable_if_t<detail::is_compatible_v<typename F::mod_type, typename E::mod_type> != compatibility::incompatible, bool>
{
    assert(l.mod && r.mod && l.mod.compatible_with(r.mod) == compatibility::compatible);
    return l.get() == r.evaluate().get();
}
template<detail::derived_mod_expr E, detail::derived_mod_expr F>
constexpr auto operator!=(const E& l, const F& r) noexcept
-> std::enable_if_t<detail::is_compatible_v<typename F::mod_type, typename E::mod_type> != compatibility::incompatible, bool>
{
    return !(l == r);
}
template<detail::expression E, detail::derived_mod_expr F>
constexpr bool operator==(const E& l, const F& r) noexcept
{
    return r.get() == expr_to_entity(l);
}
template<detail::expression E, detail::derived_mod_expr F>
constexpr bool operator!=(const E& l, const F& r) noexcept
{
    return !(l == r);
}

template<detail::expression F, detail::derived_mod_expr E>
constexpr bool operator==(const E& l, const F& r) noexcept
{
    return l.get() == expr_to_entity(r);
}
template<detail::expression F, detail::derived_mod_expr E>
constexpr bool operator!=(const E& l, const F& r) noexcept
{
    return !(l == r);
}

}

namespace std {

template<class Mod>
struct hash<chao::modint<Mod>> {
    constexpr hash() = default;
    constexpr hash(const hash&) = default;
    constexpr hash(hash&&) = default;
    constexpr hash& operator=(const hash&) = default;
    constexpr hash& operator=(hash&&) = default;
    constexpr ~hash() = default;

    constexpr std::size_t operator()(const chao::modint<Mod>& x) const noexcept {
        return (std::size_t)x.get();
    }
};

}
