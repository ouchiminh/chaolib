#pragma once

#include <cstddef>
#include <ranges>
#include <tuple>
#include <type_traits>
#include <utility>
#include <valarray>

#include "../mp_int.hpp"
#include "modint.hpp"
#include "operators.hpp"
#include "primality.hpp"

namespace chao {
template<detail::expression Int>
class mod_valarray : std::vector<modint<dynamic_modulus<std::decay_t<decltype(expr_to_entity(std::declval<Int>()))>>>>{
public:
    using int_type = std::decay_t<decltype(expr_to_entity(std::declval<Int>()))>;
    using value_type = modint<dynamic_modulus<int_type>>;
    using mod_type = typename value_type::mod_type;

    using std::vector<value_type>::vector;
    using std::vector<value_type>::operator[];
    using std::vector<value_type>::at;
    using std::vector<value_type>::front;
    using std::vector<value_type>::back;
    using std::vector<value_type>::data;
    using std::vector<value_type>::begin;
    using std::vector<value_type>::end;
    using std::vector<value_type>::rbegin;
    using std::vector<value_type>::rend;
    using std::vector<value_type>::cbegin;
    using std::vector<value_type>::cend;
    using std::vector<value_type>::crbegin;
    using std::vector<value_type>::crend;
    using std::vector<value_type>::size;
private:
    template<class U>
    inline constexpr static bool false_v = false;
public:
    mod_valarray() = default;

    template<class ValRange, class ModRange>
    requires 
        std::ranges::range<ValRange> && std::ranges::range<ModRange> &&
        std::is_convertible_v<int_type, std::ranges::range_value_t<ValRange>> && 
        std::is_convertible_v<int_type, std::ranges::range_value_t<ModRange>> 
    mod_valarray(ValRange&& vr, ModRange&& mr) {
        using std::ranges::size, std::ranges::begin;
        assert(size(vr) == size(mr));
        std::size_t s = size(vr);
        auto vbegin = begin(vr), mbegin = begin(mr);
        this->resize(s);
        for (std::size_t i = 0; i < s; ++i) {
            (*this)[i] = value_type{*vbegin++, mod_type(*mbegin++)};
        }
    }

    operator value_type () const {
        return crt(*this);
    }

    template<detail::expression T>
    friend bool operator==(const T& lhs, const mod_valarray& rhs);
    template<detail::expression T>
    friend bool operator==(const mod_valarray& lhs, const T& rhs);

    template<class T>
    mod_valarray& operator+=(const T& rhs) {
        if constexpr (std::is_same_v<std::remove_cvref_t<T>, mod_valarray>) {
            assert(size() == rhs.size());
            for (std::size_t i = 0; i < size(); ++i) {
                (*this)[i] += rhs[i];
            }
        } else if constexpr (detail::mod_expr<T>) {
            auto&& val = rhs.evaluate();
            for (std::size_t i = 0; i < size(); ++i) {
                (*this)[i] += val;
            }
        } else if constexpr (detail::expression<T>) {
            decltype(auto) val = expr_to_entity(rhs);
            for (std::size_t i = 0; i < size(); ++i) {
                (*this)[i] += val;
            }
        } else {static_assert(false_v<T>);}
        return *this;
    }
    template<class T>
    mod_valarray& operator-= (const T& rhs) {
        if constexpr (std::is_same_v<std::remove_cvref_t<T>, mod_valarray>) {
            assert(size() == rhs.size());
            for (std::size_t i = 0; i < size(); ++i) {
                (*this)[i] -= rhs[i];
            }
        } else if constexpr (detail::mod_expr<T>) {
            auto&& val = rhs.evaluate();
            for (std::size_t i = 0; i < size(); ++i) {
                (*this)[i] -= val;
            }
        } else if constexpr (detail::expression<T>) {
            decltype(auto) val = expr_to_entity(rhs);
            for (std::size_t i = 0; i < size(); ++i) {
                (*this)[i] -= val;
            }
        } else {static_assert(false_v<T>);}
        return *this;
    }
    template<class T>
    mod_valarray& operator*= (const T& rhs) {

        if constexpr (std::is_same_v<std::remove_cvref_t<T>, mod_valarray>) {
            assert(size() == rhs.size());
            for (std::size_t i = 0; i < size(); ++i) {
                (*this)[i] *= rhs[i];
            }
        } else if constexpr (detail::mod_expr<std::remove_cvref_t<T>>) {
            auto&& val = rhs.evaluate();
            for (std::size_t i = 0; i < size(); ++i) {
                (*this)[i] *= val;
            }
        } else if constexpr (detail::expression<T>) {
            decltype(auto) val = expr_to_entity(rhs);
            for (std::size_t i = 0; i < size(); ++i) {
                (*this)[i] *= val;
            }
        } else {static_assert(false_v<T>);}
        return *this;
    }
    template<class T>
    mod_valarray& operator/= (const T& rhs) {
        if constexpr (std::is_same_v<std::remove_cvref_t<T>, mod_valarray>) {
            assert(size() == rhs.size());
            for (std::size_t i = 0; i < size(); ++i) {
                (*this)[i] /= rhs[i];
            }
        } else if constexpr (detail::mod_expr<T>) {
            auto&& val = rhs.evaluate();
            for (std::size_t i = 0; i < size(); ++i) {
                (*this)[i] /= val;
            }
        } else if constexpr (detail::expression<T>) {
            decltype(auto) val = expr_to_entity(rhs);
            for (std::size_t i = 0; i < size(); ++i) {
                (*this)[i] /= val;
            }
        } else {static_assert(false_v<T>);}
        return *this;
    }
};
}
