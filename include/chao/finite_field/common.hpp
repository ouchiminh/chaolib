#pragma once

#include <array>
#include <cstddef>
#include <algorithm>
#include <type_traits>

#include "../modint.hpp"
#include "../mp_int/math.hpp"

namespace chao::detail{

template<class T, size_t dim>
using polynomial = std::array<T, dim>;

/**
 * @brief 有限体の被乗数multiplicandに原始元を掛ける
 */
template<derived_mod_expr T, auto ...PrimitivePolynomial>
constexpr auto xmul(const polynomial<T, sizeof...(PrimitivePolynomial)>& multiplicand) noexcept
-> polynomial<T, sizeof...(PrimitivePolynomial)>
{
    constexpr std::size_t degree = sizeof...(PrimitivePolynomial) - 1;
    constexpr polynomial<T, sizeof...(PrimitivePolynomial)> pp{T(PrimitivePolynomial)...};

    polynomial<T, sizeof...(PrimitivePolynomial)> result{};
    for(std::size_t i = 0; i < degree; ++i) {
        result[i+1] += multiplicand[i];
    }
    auto topcoeff = result.back().evaluate();
    result.back() = (typename T::int_type)0;
    if(topcoeff.get() != 0) {
        for(std::size_t i = 0; i < degree; ++i) {
            result[i] -= topcoeff * pp[i];
        }
    }
    return result;
}

template<derived_mod_expr T, auto ...PrimitivePolynomial>
constexpr auto calc_mul_table()
-> std::array<polynomial<T, sizeof...(PrimitivePolynomial)>, sizeof...(PrimitivePolynomial) * 2 - 2>
{
    using int_type = typename T::int_type;
    constexpr std::size_t degree = sizeof...(PrimitivePolynomial) - 1;
    using polynomial_t = polynomial<T, degree + 1>;
    std::array<polynomial_t, degree * 2> result{};
    for(size_t i = 0; i < degree; ++i) {
        result[i][i] = (int_type)1;
    }
    for(size_t i = degree; i < degree * 2; ++i) {
        result[i] = xmul<T, PrimitivePolynomial...>(result[i-1]);
    }
    return result;
}

class ff_expr_base{};

template<auto Characteristic, auto ...PrimitivePolynomial>
class ff_property : public ff_expr_base{
public:
    typedef std::decay_t<decltype(Characteristic)> int_type;
    static constexpr int_type characteristic = Characteristic;
    static constexpr std::size_t degree = sizeof...(PrimitivePolynomial) - 1;

    typedef modint<mod<characteristic>> underlying_type;
    typedef std::array<underlying_type, degree + 1> repr_t;
    typedef mp_int<sign::mp_signed, std::max((std::size_t)64, sizeof(characteristic) * 8) * degree> order_type;

    static_assert((std::is_same_v<int_type, std::decay_t<decltype(PrimitivePolynomial)>> && ...) && ((PrimitivePolynomial < Characteristic) && ...));
    static constexpr polynomial<underlying_type, degree> primitive{underlying_type(PrimitivePolynomial)...};
    static constexpr std::array<polynomial<underlying_type, degree + 1>, degree * 2> mul_table = calc_mul_table<underlying_type, PrimitivePolynomial...>();

    static constexpr auto calc_order() noexcept
    -> mp_int<sign::mp_signed, std::max((std::size_t)64, sizeof(characteristic) * 8) * degree> {
        typedef mp_int<sign::mp_signed, std::max((std::size_t)64, sizeof(characteristic) * 8) * degree> order_int_type;
        order_int_type bigchar = characteristic;
        return bi_pow(bigchar, degree);
    }
    static constexpr order_type order = calc_order();
};

template<class T>
concept ff_expr = std::is_base_of_v<ff_expr_base, std::remove_cvref_t<T>>;

}

namespace chao{

template<detail::ff_expr E, detail::ff_expr F>
struct is_same_field:
    public std::conditional_t<
        std::is_same_v<typename E::property_t, typename F::property_t>,
        std::true_type,
        std::false_type
    >
{};
template<detail::ff_expr E, detail::ff_expr F>
inline constexpr bool is_same_field_v = is_same_field<E, F>::value;

template<detail::ff_expr E, detail::ff_expr F>
struct is_isomorphic:
    public std::conditional_t<
        E::characteristic == F::characteristic && E::degree == F::degree,
        std::true_type,
        std::false_type
    >
{};
template<detail::ff_expr E, detail::ff_expr F>
inline constexpr bool is_isomorphic_v = is_isomorphic<E, F>::value;

}
