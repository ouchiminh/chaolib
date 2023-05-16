#pragma once

#include "finite_field.hpp"

namespace chao::detail {

#define DEF_FF_EXPR(expr_name, op) \
template<ff_expr E, ff_expr F>\
class expr_name\
    : public std::enable_if_t<is_same_field_v<E, F>, typename E::property_t>\
{\
public:\
    using property_t = typename E::property_t;\
    using typename property_t::int_type;\
    using typename property_t::underlying_type;\
    using typename property_t::repr_t;\
    using property_t::characteristic;\
    using property_t::degree;\
    using property_t::primitive;\
    using property_t::order;\
    using field_type = typename E::field_type;\
\
    constexpr expr_name(const E& exp1, const F& exp2)\
        : exp1_{exp1}\
        , exp2_{exp2}\
    {}\
\
    constexpr field_type evaluate() const noexcept {\
        field_type result = exp1_.evaluate();\
        return result op##= exp2_.evaluate();\
    }\
    constexpr void evaluate(field_type& dest) const noexcept {\
        exp1_.evaluate(dest);\
        dest op##= exp2_;\
    }\
private:\
    const E& exp1_;\
    const F& exp2_;\
}

DEF_FF_EXPR(ff_add_expr, +);
DEF_FF_EXPR(ff_sub_expr, -);
DEF_FF_EXPR(ff_mul_expr, *);
DEF_FF_EXPR(ff_div_expr, /);

#undef DEF_FF_EXPR

template<expression E, ff_expr F>
class ff_scalar_mul_expr
    : public std::remove_cvref_t<F>::property_t
{
public:
    using property_t = typename F::property_t;
    using typename property_t::int_type;
    using typename property_t::underlying_type;
    using typename property_t::repr_t;
    using property_t::characteristic;
    using property_t::degree;
    using property_t::primitive;
    using property_t::order;
    using field_type = typename F::field_type;

    constexpr ff_scalar_mul_expr(const E& exp1, const F& exp2)
        : exp1_{exp1}
        , exp2_{exp2}
    {}

    constexpr field_type evaluate() const noexcept {
        field_type result = exp2_.evaluate();
        return result *= exp1_;
    }
    constexpr void evaluate(field_type& dest) const noexcept {
        exp2_.evaluate(dest);
        dest *= exp1_;
    }
private:
    const E& exp1_;
    const F& exp2_;
};

}