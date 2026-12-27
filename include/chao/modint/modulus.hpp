#pragma once
#include <concepts>
#include <functional>
#include <tuple>
#include <type_traits>

#include "../mp_int.hpp"

namespace chao {

enum class compatibility {
    incompatible, compatible, dynamic
};

namespace detail {

struct modulus_base {};

template<expression E>
struct basic_modulus : public modulus_base {
    using int_type = E;
    static constexpr unsigned int bit_length = bit_length_v<E>;
    static constexpr unsigned int r_bit_len = bit_length / 2 - 1;
    static constexpr int_type R = int_type(1) << (r_bit_len);
    static constexpr int_type R_minus = R - 1;


    static constexpr int_type montgomery_reduction(const int_type& T, const int_type& mod, [[maybe_unused]] const int_type& r_inv, const int_type& m_dash) noexcept {
        int_type t = (T + (((R_minus & T) * (R_minus & m_dash)) & R_minus) * mod) >> (r_bit_len);
        return t >= mod ? t - mod : t;
    }
    static constexpr int_type montgomery_representation(const int_type& t, const int_type& mod, const int_type& r_inv, const int_type& r_2, const int_type& m_dash) noexcept {
        return montgomery_reduction(t * r_2, mod, r_inv, m_dash);
    }
};

} // namespace detail

template<detail::expression E>
struct dynamic_modulus;
template<auto M>
struct mod;

template<auto M>
requires (popcount(M) != 1u)
struct mod<M> : public detail::basic_modulus<std::remove_cvref_t<decltype(M)>> {
    using int_type = std::enable_if_t<detail::expression<std::remove_cvref_t<decltype(M)>> ,std::remove_cvref_t<decltype(M)>>;
    static constexpr unsigned int bit_length = detail::bit_length_v<int_type>;
    static constexpr int_type value = M;
    using detail::basic_modulus<int_type>::R;
    static constexpr int_type R_inv = mod_abs(std::get<1>(ex_gcd(R, M)), M);
    static constexpr int_type R_2 = (R % M) * (R % M) % M;
    static constexpr int_type M_dash = mod_abs<int_type>(R - std::get<1>(ex_gcd(M, R)), R);
    static_assert(value < R);
    static_assert(std::get<0>(ex_gcd(R, value)) == 1, "gcd(R, mod) != 1");

    static constexpr int_type montgomery_representation(const int_type& t) noexcept {
        return detail::basic_modulus<int_type>::montgomery_representation(t, value, R_inv, R_2, M_dash);
    }
    static constexpr int_type montgomery_reduction(const int_type& T) noexcept {
        return detail::basic_modulus<int_type>::montgomery_reduction(T, value, R_inv, M_dash); 
    }
    static constexpr int_type remainder(const int_type t) noexcept {
        return montgomery_reduction(montgomery_representation(t));
    }
    
    constexpr mod() = default;

    constexpr const int_type& get_modulus() const noexcept { return value; }
    template<class OtherType>
    constexpr compatibility compatible_with([[maybe_unused]] const dynamic_modulus<OtherType>& m) const noexcept {
        if(std::is_constant_evaluated()) return compatibility::dynamic;
        return m.get_modulus() == value ? compatibility::compatible : compatibility::incompatible;
    }
    template<auto N>
    constexpr compatibility compatible_with(mod<N>) const noexcept {
        return N == value ? compatibility::compatible : compatibility::incompatible;
    }
    constexpr operator bool() const noexcept { return true; }
};

template<auto M>
requires (popcount(M) == 1u) && (M >= 2)
struct mod<M> : public detail::basic_modulus<std::remove_cvref_t<decltype(M)>> {
    using int_type = std::enable_if_t<detail::expression<std::remove_cvref_t<decltype(M)>> ,std::remove_cvref_t<decltype(M)>>;
    static constexpr unsigned int bit_length = detail::bit_length_v<int_type>;
    static constexpr int_type value = M;
    static constexpr int_type mask = value - 1;
    static constexpr int_type montgomery_representation(const int_type& t) noexcept {
        return t & mask;
    }
    static constexpr int_type montgomery_reduction(const int_type& T) noexcept {
        return T & mask;
    }
    static constexpr int_type remainder(const int_type t) noexcept {
        return t & mask;
    }
    
    constexpr mod() = default;

    constexpr const int_type& get_modulus() const noexcept { return value; }
    template<class OtherType>
    constexpr compatibility compatible_with([[maybe_unused]] const dynamic_modulus<OtherType>& m) const noexcept {
        if(std::is_constant_evaluated()) return compatibility::dynamic;
        return m.get_modulus() == value ? compatibility::compatible : compatibility::incompatible;
    }
    template<auto N>
    constexpr compatibility compatible_with(mod<N>) const noexcept {
        return N == value ? compatibility::compatible : compatibility::incompatible;
    }
    constexpr operator bool() const noexcept { return true; }
};


template<detail::expression E>
requires detail::derived_expression<E>
struct dynamic_modulus<E> : public detail::basic_modulus<E>{
    static constexpr unsigned int bit_length = detail::bit_length_v<std::remove_cvref_t<E>>;
    using int_type = E;
    using detail::basic_modulus<int_type>::R;
    dynamic_modulus() = default;
    dynamic_modulus(const int_type& m) noexcept {
        set_modulus(m);
    }

    int_type montgomery_representation(const int_type& t) const noexcept {
        return represent_(t, value_, R_inv_, R_2_, M_dash_);
        // return detail::basic_modulus<int_type>::montgomery_representation(t, value_, R_inv_, R_2_, M_dash_);
    }
    int_type montgomery_reduction(const int_type& T) const noexcept {
        return reduce_(T, value_, R_inv_, R_2_, M_dash_);
        // return detail::basic_modulus<int_type>::montgomery_reduction(T, value_, R_inv_, M_dash_);
    }
    int_type remainder(const int_type& t) const noexcept{
        return montgomery_reduction(montgomery_representation(t));
    }
    void set_modulus(const int_type& m) noexcept {
        int ml = expr_to_entity(m % 2);
        value_ = m;
        switch(ml) {
        case 0:
            using std::popcount, chao::popcount;
            if (popcount(value_) == 1) {
                reduce_ = [](
                    const int_type& t,
                    const int_type& value,
                    [[maybe_unused]] const int_type& r_inv,
                    [[maybe_unused]] const int_type& r_2,
                    [[maybe_unused]] const int_type& m_dash
                ) -> int_type {
                    return t & (value - 1);
                };
                represent_ = [](
                    const int_type& t,
                    const int_type& value,
                    [[maybe_unused]] const int_type& r_inv,
                    [[maybe_unused]] const int_type& r_2,
                    [[maybe_unused]] const int_type& m_dash
                ) -> int_type {
                    return t & (value - 1);
                };
            } else {
                reduce_ = [](
                    const int_type& t,
                    const int_type& value,
                    [[maybe_unused]] const int_type& r_inv,
                    [[maybe_unused]] const int_type& r_2,
                    [[maybe_unused]] const int_type& m_dash
                ) -> int_type {
                    return t % value;
                };
                represent_ = [](
                    const int_type& t,
                    const int_type& value,
                    [[maybe_unused]] const int_type& r_inv,
                    [[maybe_unused]] const int_type& r_2,
                    [[maybe_unused]] const int_type& m_dash
                ) -> int_type {
                    return t % value;
                };
            }
            break;
        case 1:
            assert(m < R);
            int_type d;
            std::tie(d, R_inv_, M_dash_) = ex_gcd(R, m);

            assert(d == 1);

            M_dash_ = mod_abs((int_type)(R - M_dash_), R);
            R_inv_ = mod_abs(R_inv_, m);
            R_2_ = ((R % m) * (R % m)) % m;
            reduce_ = [](
                const int_type& t,
                const int_type& value,
                const int_type& r_inv,
                [[maybe_unused]] const int_type& r_2,
                const int_type& m_dash
            ) -> int_type {
                return detail::basic_modulus<int_type>::montgomery_reduction(t, value, r_inv, m_dash);
            };
            represent_ = [](
                const int_type& t,
                const int_type& value,
                const int_type& r_inv,
                const int_type& r_2,
                const int_type& m_dash
            ) -> int_type {
                return detail::basic_modulus<int_type>::montgomery_representation(t, value, r_inv, r_2, m_dash);
            };
            break;
        }
    }
    const int_type& get_modulus() const noexcept { return value_; }

    template<class OtherType>
    constexpr compatibility compatible_with(const dynamic_modulus<OtherType>& m) const noexcept {
        if (std::is_constant_evaluated()) return compatibility::dynamic;
        return m.get_modulus() == get_modulus() || (((bool)*this ^ (bool)m) && ((bool)*this || (bool)m)) ? compatibility::compatible : compatibility::incompatible;
    }
    template<typename detail::basic_modulus<int_type>::int_type N>
    constexpr compatibility compatible_with(mod<N> m) const noexcept {
        return m.compatible_with(*this);
    }

    operator bool() const noexcept {
        return value_ >= 2 ? true : false;
    }
private:
    int_type value_ = 0;
    int_type R_inv_;
    int_type R_2_;
    int_type M_dash_;

    // int_type (*reduce_)(const int_type&, const int_type&, const int_type&, const int_type&, const int_type&);
    // int_type (*represent_)(const int_type&, const int_type&, const int_type&, const int_type&, const int_type&);
    std::function<int_type(const int_type&, const int_type&, const int_type&, const int_type&, const int_type&)> reduce_;
    std::function<int_type(const int_type&, const int_type&, const int_type&, const int_type&, const int_type&)> represent_;
};

template<detail::expression E>
requires (!detail::derived_expression<E>) && std::integral<E>
struct dynamic_modulus<E> : public detail::basic_modulus<E>{
    static constexpr unsigned int bit_length = detail::bit_length_v<std::remove_cvref_t<E>>;
    using int_type = E;
    dynamic_modulus() = default;
    dynamic_modulus(const int_type& m) noexcept {
        set_modulus(m);
    }

    int_type montgomery_representation(const int_type& t) const noexcept {
        return t % value_;
    }
    int_type montgomery_reduction(const int_type& T) const noexcept {
        return T % value_;
    }
    int_type remainder(const int_type& t) const noexcept{
        return t % value_;
    }
    void set_modulus(const int_type& m) noexcept {
        value_ = m;
    }
    const int_type& get_modulus() const noexcept { return value_; }

    template<class OtherType>
    constexpr compatibility compatible_with(const dynamic_modulus<OtherType>& m) const noexcept {
        if (std::is_constant_evaluated()) return compatibility::dynamic;
        return m.get_modulus() == get_modulus() || (((bool)*this ^ (bool)m) && ((bool)*this || (bool)m)) ? compatibility::compatible : compatibility::incompatible;
    }
    template<typename detail::basic_modulus<int_type>::int_type N>
    constexpr compatibility compatible_with(mod<N> m) const noexcept {
        return m.compatible_with(*this);
    }

    operator bool() const noexcept {
        return value_ >= 2 ? true : false;
    }
private:
    int_type value_ = 0;
};


namespace detail {

template<class Mod1, class Mod2>
struct is_compatible;

template<auto M>
struct is_compatible<mod<M>, mod<M>>{
    static constexpr compatibility value = compatibility::compatible;
};
template<auto M, auto N>
struct is_compatible<mod<M>, mod<N>>{
    static constexpr compatibility value = M == N ? compatibility::compatible : compatibility::incompatible;
};

template<class M, class N>
struct is_compatible<dynamic_modulus<N>, M> {
    static constexpr compatibility value = compatibility::dynamic;
};
template<class M, class N>
struct is_compatible<M, dynamic_modulus<N>> {
    static constexpr compatibility value = compatibility::dynamic;
};
template<class M, class N>
struct is_compatible<dynamic_modulus<M>, dynamic_modulus<N>> {
    static constexpr compatibility value = compatibility::dynamic;
};

template<class Mod1, class Mod2>
inline constexpr compatibility is_compatible_v = is_compatible<Mod1, Mod2>::value;

template<class M>
concept derived_from_mod_type = std::is_base_of_v<detail::modulus_base, M>;

} // namespace detail

}
