#pragma once

#include <cstddef>
#include <ranges>
#include <tuple>
#include <type_traits>
#include <utility>
#include <valarray>

#include "../mp_int.hpp"
#include "../group.hpp"
#include "modint.hpp"
#include "operators.hpp"
#include "primality.hpp"

namespace chao {

namespace detail{

struct mod_valarray_base{};

template<class E>
concept derived_mod_valarray_expr = std::is_base_of_v<mod_valarray_base, std::remove_cvref_t<E>>;

template<class E>
concept mod_valarray_expr = (derived_mod_valarray_expr<E> || expression<E>);

}// namespace detail

template<detail::expression Int>
class mod_valarray :
    std::vector<modint<dynamic_modulus<std::decay_t<decltype(expr_to_entity(std::declval<Int>()))>>>>,
    public detail::mod_valarray_base    
{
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
    using std::vector<value_type>::pop_back;
    using std::vector<value_type>::push_back;
    using std::vector<value_type>::emplace_back;
    using std::vector<value_type>::reserve;
private:
    template<class U>
    inline constexpr static bool false_v = false;
public:
    mod_valarray() = default;
    mod_valarray(const mod_valarray&) = default;
    mod_valarray(mod_valarray&&) = default;

    mod_valarray& operator=(const mod_valarray&) = default;
    mod_valarray& operator=(mod_valarray&&) = default;
    mod_valarray& operator=(group::id_type) {
        for (auto& x : *this) x = 1;
        return *this;
    }
    template<detail::expression T>
    mod_valarray& operator=(T&& rhs) {
        decltype(auto) val = expr_to_entity(rhs);
        for (auto& x : *this) x = val;
        return *this;
    }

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

    mod_valarray inv() && {
        mod_valarray tmp = std::move(*this);
        for (auto& x : tmp) x = x.inv();
        return tmp;
    }

    mod_valarray inv() const & {
        mod_valarray tmp = *this;
        return ((mod_valarray&&)tmp).inv();
    }

    operator value_type () const {
        return crt(*this);
    }

    int_type get() const {
        return ((value_type)*this).get();
    }

    static constexpr group::id_type identity() {
        return chao::group::identity;
    }

    template<detail::mod_valarray_expr L, detail::mod_valarray_expr R>
    requires ((detail::derived_mod_valarray_expr<L> ^ detail::derived_mod_valarray_expr<R>) == 1)
    friend bool operator==(L&& lhs, R&& rhs){
        if constexpr (detail::derived_mod_valarray_expr<L>) {
            decltype(auto) val = expr_to_entity(rhs);
            return ((value_type)lhs).get() == val;
        } else {
            return rhs == lhs;
        }
    }
    template<detail::mod_valarray_expr L, detail::mod_valarray_expr R>
    requires ((detail::derived_mod_valarray_expr<L> ^ detail::derived_mod_valarray_expr<R>) == 1)
    friend bool operator!=(L&& lhs, R&& rhs) {
        return !(lhs == rhs);
    }

    mod_valarray operator-() && {
        mod_valarray tmp = std::move(*this);
        for (auto& x : tmp) x = -x;
        return tmp;
    }

    mod_valarray operator-() const & {
        mod_valarray tmp = *this;
        return -(mod_valarray&&)tmp;
    }

#define DEF_COMPASIGN_OP(op)\
    template<detail::mod_valarray_expr E>\
    mod_valarray& operator op (E&& rhs) {\
        if constexpr (detail::derived_mod_valarray_expr<E>) {\
            assert(size() == rhs.size());\
            mod_valarray tmp = std::forward<E>(rhs);\
            for (std::size_t i = 0; i < size(); ++i) {\
                assert((*this)[i].mod.get_modulus() == tmp[i].mod.get_modulus());\
                (*this)[i] op tmp[i];\
            }\
        } else if constexpr (detail::expression<E>) {\
            decltype(auto) val = expr_to_entity(rhs);\
            for (std::size_t i = 0; i < size(); ++i) {\
                (*this)[i] op val;\
            }\
        } else {static_assert(false_v<E>);}\
        return *this;\
    }

    DEF_COMPASIGN_OP(+=)
    DEF_COMPASIGN_OP(-=)
    DEF_COMPASIGN_OP(*=)
    DEF_COMPASIGN_OP(/=)
#undef DEF_COMPASIGN_OP

#define DEF_COMMUTATIVE_OP(op)\
    template<detail::mod_valarray_expr L, detail::mod_valarray_expr R>\
    requires (detail::derived_mod_valarray_expr<L> || detail::derived_mod_valarray_expr<R>)\
    friend mod_valarray operator op (L&& lhs, R&& rhs) {\
        if constexpr (detail::expression<L>){\
            return std::forward<L>(rhs) op std::forward<R>(lhs);\
        } else {\
            mod_valarray tmp = std::forward<L>(lhs);\
            tmp op##= std::forward<R>(rhs);\
            return tmp;\
        }\
    }

    DEF_COMMUTATIVE_OP(+)
    DEF_COMMUTATIVE_OP(-)
    DEF_COMMUTATIVE_OP(*)

#undef DEF_COMMUTATIVE_OP

    template<detail::derived_mod_valarray_expr E>
    friend mod_valarray operator/(E&& lhs, const mod_valarray& rhs) {
        static_assert(std::is_same_v<std::decay_t<E>, mod_valarray>);
        assert(lhs.size() == rhs.size());
        mod_valarray tmp = std::forward<E>(lhs);
        tmp /= rhs;
        return tmp;
    }
};

}
