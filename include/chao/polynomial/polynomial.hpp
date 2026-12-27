/*
 * polynomial.hpp
 * This file is part of libPolynomial
 *
 * Copyright (C) 2012 - prime number
 *
 * libPolynomial is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 3 of the License, or
 * (at your option) any later version.
 *
 * libPolynomial is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 * See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with libPolynomial. If not, see <http://www.gnu.org/licenses/>.
 */

#pragma once
#include <algorithm>
#include <bit>
#include <format>
#include <functional>
#include <initializer_list>
#include <iostream>
#include <list>
#include <numeric>
#include <regex>
#include <string>
#include <string_view>
#include <stack>
#include <sstream>
#include <stdarg.h>
#include <utility>
#include <vector>

#include "coefficients.hpp"
#include "../finite_field.hpp"
#include "../mp_int/math.hpp"
#include "../mp_int/conversion.hpp"

namespace chao {


template<typename T, typename U = int>
class polynomial
{
public:
    using index_type = typename coefficients<T, U>::index_type;
    static constexpr int THRESHOLD_KARATSUBA = 20;
    constexpr polynomial();
    constexpr polynomial(const polynomial<T,U> &);
    explicit constexpr polynomial(const coefficients<T, U> &);
    explicit constexpr polynomial(coefficients<T, U> &&);
    explicit constexpr polynomial(const T &);
    explicit constexpr polynomial(std::initializer_list<T>&& il);
    template<class V> requires (!std::is_same_v<V, U>)
    constexpr polynomial(const polynomial<T, V>&);

    constexpr polynomial diff() const;
    constexpr polynomial i_integ(const T &) const;
    constexpr T d_integ(const T &, const T &) const;
    constexpr polynomial to_monique() const;
    /**
     * @brief 
     * Do division and return quotient and remainder.
     * @param divisor divisor
     * @return `std::pair<polynomial, polynomial>` First element is quotient, second element is remainder.
     */
    constexpr std::pair<polynomial&, polynomial> div(const polynomial& divisor) &;
    constexpr static polynomial variable();
    constexpr static polynomial monomial(const index_type &, const T &);
    constexpr static polynomial constant(const T &);

    constexpr polynomial operator+(const polynomial<T, U> &) const;
    constexpr polynomial operator+(const T &) const;
    constexpr polynomial &operator+=(const polynomial<T, U> &);
    constexpr polynomial &operator+=(const T &);
    constexpr polynomial operator-(const polynomial<T, U> &) const;
    constexpr polynomial operator-(const T &) const;
    constexpr polynomial operator-()const;
    constexpr polynomial & operator-=(const polynomial<T,U> &);
    constexpr polynomial & operator-=(const T &);
    constexpr polynomial operator*(const polynomial<T, U> &) const;
    constexpr polynomial operator*(const T &)const;
    constexpr polynomial & operator*=(const polynomial<T,U> &);
    constexpr polynomial & operator*=(const T &);
    constexpr polynomial operator^(const index_type &)const;
    constexpr polynomial & operator^=(index_type);
    constexpr polynomial operator/(const polynomial<T,U> &)const;
    constexpr polynomial operator/(const T &)const;
    constexpr polynomial & operator/=(const polynomial<T,U> &);
    constexpr polynomial operator%(const polynomial<T, U> &) const;
    constexpr polynomial & operator%=(const polynomial<T,U> &);
    constexpr polynomial & operator=(const polynomial<T,U> &);
    constexpr polynomial &operator=(const T &);
    constexpr bool operator==(const polynomial<T, U> &) const;
    constexpr bool operator==(const T &) const;
    constexpr bool operator!=(const polynomial<T, U> &) const;
    constexpr bool operator!=(const T &) const;
    constexpr T operator()(const T &) const;
    constexpr const T& operator[](const index_type &) const;

    constexpr index_type degree()const;
    constexpr coefficients<T, U>& get_poly() noexcept;
    constexpr const coefficients<T, U> &get_poly() const noexcept;
    constexpr void set_poly(const coefficients<T, U> &);
    constexpr void set_poly(coefficients<T, U> &&) noexcept;
    void set_poly(const std::string& poly, std::string_view variable = "x");
    std::string get_str(std::string_view variable = "x")const;
    constexpr bool is_factor(const polynomial<T, U> &) const;

private:
    coefficients<T, U> cefs_;
    inline static long long _count = 0;
};
} //namespace chao
#include "power.hpp"
namespace chao {

template<typename T,typename U>
constexpr polynomial<T,U> operator+(const T & x,const polynomial<T,U> & y)
{
    return y+x;
}

template<typename T,typename U>
constexpr polynomial<T,U> operator-(const T & x,const polynomial<T,U> & y)
{
    return -y+x;
}

template<typename T,typename U>
constexpr polynomial<T,U> operator*(const T & x,const polynomial<T,U> & y)
{
    return y*x;
}

template <typename T, typename U>
constexpr std::pair<polynomial<T, U>&, polynomial<T, U>> polynomial<T, U>::div(const polynomial &y) &
{
    const index_type xsize = cefs_.degree() + 1;
    const index_type ysize = y.cefs_.degree() + 1;
    if(xsize < ysize)
    {
        auto cp = *this;
        *this = polynomial(T(0));
        return {*this, cp};
    }
    const index_type deg = y.degree();
    const index_type loop = xsize-deg;
    coefficients<T, U> ary;

    [[maybe_unused]] T inv{};
    if constexpr (detail::ff_expr<T>)
        inv = y.cefs_[deg].inv();

    ary.resize(loop);
    for(index_type i = loop-1;i >= 0;--i)
    {
        if constexpr (detail::ff_expr<T>)
            ary.assign_at(i, (this->cefs_[i+deg])*inv);
        else
            ary.assign_at(i, (this->cefs_[i+deg])/(y.cefs_[deg]));
        *this -= polynomial::monomial(i,1)*y*ary[i];
    }
    std::swap(cefs_, ary);
    return {*this, polynomial(std::move(ary))};
}

template <typename T, typename U>
constexpr polynomial<T, U> polynomial<T, U>::variable()
{
    coefficients<T, U> ary;
    ary.resize(2);
    ary.assign_at(0, T());
    ary.assign_at(1, 1);
    return polynomial(ary);
}

template<typename T,typename U>
constexpr polynomial<T,U> polynomial<T,U>::monomial(const index_type& degree,const T & cef)
{
    coefficients<T, U> ary;
    ary.resize(degree + 1);
    ary.assign_at(degree, cef);
    return polynomial(std::move(ary));
}

template <typename T, typename U>
constexpr polynomial<T, U> polynomial<T, U>::constant(const T & coef)
{
    return polynomial(coef);
}

template<typename T,typename U>
constexpr polynomial<T,U>::polynomial(const coefficients<T, U> & ary)
    : cefs_(ary)
{}

template <typename T, typename U>
constexpr polynomial<T, U>::polynomial(coefficients<T, U> && ary)
    : cefs_(std::move(ary))
{}

template<typename T,typename U>
constexpr polynomial<T,U>::polynomial(const polynomial<T,U> & poly)
    : cefs_(poly.cefs_)
{}

template<typename T,typename U>
constexpr polynomial<T,U>::polynomial(const T & val)
{
    cefs_.assign_at(0, val);
}

template <typename T, typename U>
inline constexpr polynomial<T, U>::polynomial(std::initializer_list<T> &&il)
    : cefs_(std::move(il))
{}

template<typename T,typename U>
template<class V> requires (!std::is_same_v<V, U>)
constexpr polynomial<T,U>::polynomial(const polynomial<T, V>& other) {
    static_assert(std::is_convertible_v<detail::index_type_of_t<V>, detail::index_type_of_t<U>>);
    cefs_.resize(other.degree() + 1);
    index_type i = -1;
    T v{};
    do {
        std::tie(i, v) = other.get_poly().next_term(i);
        cefs_.assign_at(i, v);
    } while (i < other.degree());
}

template<typename T,typename U>
constexpr polynomial<T,U>::polynomial()
{
    cefs_.assign_at(0, T());
}

template<typename T,typename U>
constexpr polynomial<T,U> polynomial<T,U>::diff()const
{
    const index_type size = cefs_.degree() + 1;
    coefficients<T, U> ary;
    ary.resize(size-1);
    for (index_type i = 1; i < size; i = cefs_.next_index(i))
    {
        ary.assign_at(i-1, cefs_[i]*i);
    }
    ary.finalize();
    return polynomial(std::move(ary));
}

template<typename T,typename U>
constexpr polynomial<T,U> polynomial<T,U>::i_integ(const T & c)const
{
    const index_type size = cefs_.degree() + 1;
    coefficients<T, U> ary;
    index_type i;
    ary.resize(size+1);
    for(i = 0;i < size;i++)
    {
        ary.assign_at(i+1, cefs_[i]/(i+1));
    }
    ary.assign_at(0, c);
    ary.finalize();
    return polynomial(std::move(ary));
}

template<typename T,typename U>
constexpr T polynomial<T,U>::d_integ(const T & start,const T & end)const
{
    polynomial integ = (*this).i_integ(0);
    return integ(end) - integ(start);
}

template<typename T,typename U>
constexpr polynomial<T,U> polynomial<T,U>::to_monique() const
{
    return *this / cefs_[cefs_.degree()];
}

template<typename T,typename U>
constexpr polynomial<T,U> polynomial<T,U>::operator+(const polynomial<T,U> & y)const
{
    polynomial poly = polynomial(*this);
    poly += y;
    return poly;
}

template<typename T,typename U>
constexpr polynomial<T,U> polynomial<T,U>::operator+(const T & y)const
{
    polynomial poly = polynomial(*this);
    poly += polynomial(y);
    return poly;
}

template<typename T,typename U>
constexpr polynomial<T,U> & polynomial<T,U>::operator+=(const polynomial<T,U> & y)
{
    const index_type xsize = cefs_.degree() + 1;
    const index_type ysize = y.cefs_.degree() + 1;
    if(xsize < ysize)
    {
        cefs_.resize(ysize);
    }
    for(index_type i = 0;i < ysize;i++)
    {
        cefs_.add_to(i, y.cefs_[i]);
    }
    cefs_.finalize();
    return *this;
}

template<typename T,typename U>
constexpr polynomial<T,U> & polynomial<T,U>::operator+=(const T & y)
{
    cefs_.add_to(0, y);
    return *this;
}

template<typename T,typename U>
constexpr polynomial<T,U> polynomial<T,U>::operator-(const polynomial<T,U> & y)const
{
    polynomial poly = polynomial(*this);
    poly -= y;
    return poly;
}

template<typename T,typename U>
constexpr polynomial<T,U> polynomial<T,U>::operator-(const T & y)const
{
    polynomial poly = polynomial(*this);
    poly -= polynomial(y);
    return poly;
}

template<typename T,typename U>
constexpr polynomial<T,U> polynomial<T,U>::operator-()const
{
    const index_type size = cefs_.degree() + 1;
    coefficients<T, U> ary;
    index_type i;
    ary.resize(size);
    for(i = 0;i < size;i++)
    {
        ary.assign_at(i, -cefs_[i]);
    }
    polynomial poly = polynomial(ary);
    return poly;
}

template<typename T,typename U>
constexpr polynomial<T,U> & polynomial<T,U>::operator-=(const T & y)
{
    cefs_.add_to(-y);
    return *this;
}

template<typename T,typename U>
constexpr polynomial<T,U> & polynomial<T,U>::operator-=(const polynomial<T,U> & y)
{
    const index_type xsize = cefs_.degree() + 1;
    const index_type ysize = y.cefs_.degree() + 1;
    if(xsize < ysize)
    {
        cefs_.resize(ysize);
    }
    index_type i;
    for(i = 0;i < ysize;i++)
    {
        cefs_.add_to(i, -y.cefs_[i]);
    }
    cefs_.finalize();
    return *this;
}

template<typename T,typename U>
constexpr polynomial<T,U> polynomial<T,U>::operator*(const polynomial<T,U> & y)const
{
    polynomial poly = *this;
    poly *= y;
    return poly;
}

template<typename T,typename U>
constexpr polynomial<T,U> polynomial<T,U>::operator*(const T & val)const
{
    polynomial poly = *this;
    poly *= val;
    return poly;
}

template<typename T,typename U>
constexpr polynomial<T,U> & polynomial<T,U>::operator*=(const polynomial<T,U> & y)
{
    const index_type xsize = cefs_.degree() + 1;
    const index_type ysize = y.cefs_.degree() + 1;
    coefficients<T, U> ary;
    ary.resize(xsize + ysize - 1);
    if(cefs_.size() > THRESHOLD_KARATSUBA && y.cefs_.size() > THRESHOLD_KARATSUBA)
    {
        if(ysize <= xsize * 2 && xsize < ysize * 2)
        {
            index_type half = xsize/2;
            polynomial x1p = polynomial(cefs_.range(0, half));
            polynomial x2p = polynomial(cefs_.range(half, cefs_.degree() + 1));
            polynomial y1p = polynomial(y.cefs_.range(0, half));
            polynomial y2p = polynomial(y.cefs_.range(half, y.cefs_.degree() + 1));
            coefficients<T, U> a = (x1p*y1p).get_poly();
            coefficients<T, U> b = ((x2p-x1p)*(y2p-y1p)).get_poly();
            coefficients<T, U> c = (x2p*y2p).get_poly();
            index_type i;
            const index_type la = a.size();
            for(i = 0; i < la; i = a.next_index(i))
            {
                ary.add_to(i, a[i]);
                ary.add_to(i+half, a[i]);
            }
            const index_type lb = b.size();
            for(i = 0; i < lb; i = b.next_index(i))
            {
                ary.add_to(i+half, -b[i]);
            }
            const index_type lc = c.size();
            for(i = 0;i < lc; i = c.next_index(i))
            {
                ary.add_to(i+half, c[i]);
                ary.add_to(i+half*2, c[i]);
            }
        }
        else if(xsize >= ysize * 2)
        {
            index_type half = xsize/2;
            polynomial x1p = polynomial(cefs_.range(0, half));
            polynomial x2p = polynomial(cefs_.range(half, cefs_.degree() + 1));
            coefficients<T, U> a = (x1p*y).get_poly();
            coefficients<T, U> b = (x2p*y).get_poly();
            index_type i;
            const index_type la = a.size();
            for(i = 0; i < la; i = a.next_index(i))
            {
                ary.add_to(i, a[i]);
            }
            const index_type lb = b.size();
            for(i = 0;i < lb; i = b.next_index(i))
            {
                ary.add_to(i+half, b[i]);
            }
        }
        else
        {
            index_type half = ysize/2;
            polynomial y1p = polynomial(y.cefs_.range(0, half));
            polynomial y2p = polynomial(y.cefs_.range(half, y.cefs_.degree() + 1));
            coefficients<T, U> a = ((*this)*y1p).get_poly();
            a.resize(half*2,0);
            coefficients<T, U> b = ((*this)*y2p).get_poly();
            b.resize(ysize,0);
            index_type i;
            const index_type la = a.size();
            for(i = 0; i < la; i = a.next_index(i))
            {
                ary.add_to(i, a[i]);
            }
            const index_type lb = b.size();
            for(i = 0; i < lb; i = b.next_index(i))
            {
                ary.add_to(i+half, b[i]);
            }
        }
    }
    else
    {
        for(index_type i = 0;i < xsize;i++)
        {
            for(index_type j = 0;j < ysize; j++)
            {
                ary.add_to(i+j, cefs_[i]*y.cefs_[j]);
            }
        }
    }
    ary.finalize();
    cefs_ = std::move(ary);
    return *this;
}

template <typename T, typename U>
inline constexpr polynomial<T, U>& polynomial<T, U>::operator*=(const T& v)
{
    for (int i = 0; i <= cefs_.degree(); ++i)
        cefs_.assign_at(i, cefs_[i] * v);
    return *this;
}

template<typename T,typename U>
constexpr polynomial<T,U> polynomial<T,U>::operator^(const index_type & index)const
{
    polynomial poly = polynomial(*this);
    poly ^= index;
    return poly;
}

template<typename T,typename U>
constexpr polynomial<T,U> & polynomial<T,U>::operator^=(index_type index)
{
    // power::poly_power(*this, *this, index);
    *this = bi_pow(*this, index);
    return *this;
}

template<typename T,typename U>
constexpr polynomial<T,U> polynomial<T,U>::operator/(const polynomial<T,U> & y)const
{
    polynomial poly = polynomial(*this);
    poly /= y;
    return poly;
}

template<typename T,typename U>
constexpr polynomial<T,U> polynomial<T,U>::operator/(const T & val)const
{
    polynomial poly = polynomial(*this);
    poly /= polynomial(val);
    return poly;
}

template<typename T,typename U>
constexpr polynomial<T,U> & polynomial<T,U>::operator/=(const polynomial<T,U> & y)
{
    // const index_type xsize = cefs_.degree() + 1;
    // const index_type ysize = y.cefs_.degree() + 1;
    // if(xsize < ysize)
    // {
    //     *this = polynomial(T(0));
    //     return *this;
    // }
    // const index_type deg = y.degree();
    // const index_type loop = xsize-deg;
    // coefficients<T, U> ary;

    // [[maybe_unused]] T inv{};
    // if constexpr (detail::ff_expr<T>)
    //     inv = y.cefs_[deg].inv();

    // ary.resize(loop);
    // for(index_type i = loop-1;i >= 0;--i)
    // {
    //     if constexpr (detail::ff_expr<T>)
    //         ary.assign_at(i, (this->cefs_[i+deg])*inv);
    //     else
    //         ary.assign_at(i, (this->cefs_[i+deg])/(y.cefs_[deg]));
    //     *this -= polynomial::monomial(i,1)*y*ary[i];
    // }
    // cefs_ = std::move(ary);
    // return *this;
    div(y);
    return *this;
}

template<typename T,typename U>
constexpr polynomial<T,U> polynomial<T,U>::operator%(const polynomial<T,U> & y)const
{
    polynomial poly = polynomial(*this);
    poly %= y;
    return poly;
}

template<typename T,typename U>
constexpr polynomial<T,U> & polynomial<T,U>::operator%=(const polynomial<T,U> & y)
{
    const index_type xsize = cefs_.degree() + 1;
    const index_type ysize = y.cefs_.degree() + 1;
    if(xsize < ysize)
    {
        return *this;
    }
    const index_type deg = ysize-1;
    const index_type loop = xsize-deg;
    [[maybe_unused]] T inv{};
    if constexpr (detail::ff_expr<T>)
        inv = y.cefs_[deg].inv();
    // coefficients<T, U> ary;
    // polynomial poly_ = polynomial(*this);
    // ary.resize(loop);
    for(index_type i = loop-1;i >= 0;i--)
    {
        T buf{};
        if constexpr (detail::ff_expr<T>)
            buf = (this->cefs_[i+deg])*inv;
        else
            buf = (this->cefs_[i+deg])/(y.cefs_[deg]);
        *this -= polynomial::monomial(i,1)*y*buf;
    }
    // *this = std::move(poly_);
    return *this;
}

template<typename T,typename U>
constexpr polynomial<T,U> & polynomial<T,U>::operator=(const polynomial<T,U> & y)
{
    cefs_ = y.cefs_;
    return *this;
}

template<typename T,typename U>
constexpr polynomial<T,U> & polynomial<T,U>::operator=(const T & val)
{
    cefs_.clear();
    cefs_.assign_at(0, val);
    return *this;
}

template<typename T,typename U>
constexpr bool polynomial<T,U>::operator==(const polynomial<T,U> & y)const
{
    return cefs_ == y.cefs_;
}

template<typename T,typename U>
constexpr bool polynomial<T,U>::operator!=(const polynomial<T,U> & y)const
{
    return cefs_ != y.cefs_;
}

template<typename T,typename U>
constexpr bool polynomial<T,U>::operator==(const T & y)const
{
    return cefs_.degree() == 0 && cefs_[0] == y;
}

template<typename T,typename U>
constexpr bool polynomial<T,U>::operator!=(const T & y)const
{
    return !(*this == y);
}

template<typename T,typename U>
constexpr T polynomial<T,U>::operator()(const T & x)const
{
    T val = 0;
    T expx = 1;
    index_type i;
    const index_type size = cefs_.degree() + 1;
    for(i = 0;i < size;i++)
    {
        val += cefs_[i]*expx;
        expx *= x;
    }
    return val;
}

template <typename T, typename U>
inline constexpr const T &polynomial<T, U>::operator[](const index_type & i) const
{
    return cefs_[i];
}

template<typename T,typename U>
constexpr typename polynomial<T,U>::index_type polynomial<T,U>::degree()const
{
    return cefs_.degree();
}

template <typename T, typename U>
constexpr coefficients<T, U> &polynomial<T, U>::get_poly() noexcept 
{
    return cefs_;
}

template <typename T, typename U>
constexpr const coefficients<T, U> &polynomial<T, U>::get_poly() const noexcept
{
    return cefs_;
}

template<typename T,typename U>
constexpr void polynomial<T,U>::set_poly(const coefficients<T, U> & ary)
{
    cefs_ = ary;
}

template <typename T, typename U>
constexpr void polynomial<T, U>::set_poly(coefficients<T, U> && ary) noexcept
{
    cefs_ = std::move(ary);
}

template <typename T, typename U>
void polynomial<T, U>::set_poly(const std::string& poly, std::string_view variable)
{
    // 文字列を項ごとに分割
    // 項の正規表現
    std::regex nomial_re(std::format(R"((\(.+?\)|[\d\w])({})?(\^\{{\d+\}})?)", variable));
    
    std::list<std::string> strlist;
    for(std::sregex_iterator it(poly.begin(), poly.end(), nomial_re), end; it != end; ++it)
    {
        strlist.push_back(it->str());
    }
    if (strlist.empty()) throw std::invalid_argument("invalid polynomial: empty");

    // 項を係数と指数に分割
    // 係数の正規表現
    std::regex coef_re(R"(^(\(.+?\)|[\d\w]))");
    // 指数の正規表現
    std::regex exp_re(std::format(R"({}\^\{{(\d+)\}}$)", variable));
    T coef;
    index_type exp;

    // strlist の各要素ごとに係数と指数を取得
    coefficients<T, U> ary;
    std::stringstream ss;
    for (const auto& str : strlist)
    {
        // 係数を取得
        std::smatch coef_match;
        if (!std::regex_search(str, coef_match, coef_re)) throw std::invalid_argument("invalid polynomial: invalid coefficients");
        // 係数の文字列に括弧がついていたら括弧を取り除く
        std::string coef_str = coef_match[1].str();
        if (coef_str.front() == '(')
        {
            coef_str.erase(0, 1);
            coef_str.pop_back();
        }
        ss.str(coef_str);
        ss.seekg(0);
        ss >> coef;
        // 指数を取得
        std::smatch exp_match;
        if (std::regex_search(str, exp_match, exp_re))
        {
            exp = from_string<index_type>(exp_match[1].str());
        }
        else
        {
            exp = 0;
        }
        // 係数と指数を代入
        if (exp >= ary.size())
        {
            ary.resize(exp + 1);
        }
        ary.assign_at(exp, coef);
    }
    set_poly(ary);
}

template<typename T,typename U>
constexpr bool polynomial<T,U>::is_factor(const polynomial<T,U> & y)const
{
    return *this == ((*this)/y)*y && (*this)%y == 0;
}

template<typename T,typename U>
std::string polynomial<T, U>::get_str(std::string_view variable) const
{
    std::stringstream ss;
    const index_type degree = this->degree();
    std::list<std::string> strlist;
    // 係数を受け取り文字列に変換するラムダ式
    auto coef2str = [](const T &coef)
    -> std::string
    {
        std::stringstream ss;
        // coefsを文字列に変換し，1文字より多い場合は前後に括弧をつける
        ss << coef;
        if (ss.str().size() > 1)
        {
            ss.str("(" + ss.str() + ")");
        }
        return ss.str();
    };

    // 0次しかない場合 または 0次の項が0以外の場合
    if (degree == 0 || cefs_[0] != T{})
    {
        strlist.push_back(coef2str(cefs_[0]));
    }

    // 1次以上の項について，0でない項のみをstrlistに追加する
    for(index_type i = 1; i <= degree; i = cefs_.next_index(i))
    {
        using std::to_string;
        if (cefs_[i] == T(0)) continue;
        auto coef = coef2str(cefs_[i]);
        strlist.push_back(std::format("{}{}^{{{}}}", coef, variable, to_string(i)));
    }
    // strlistの要素をすべて結合する
    return std::accumulate(
        std::next(strlist.rbegin()),
        strlist.rend(),
        strlist.back(),
        [](const std::string & a, const std::string & b) { return a + "+" + b; }
    );

}

template<auto ...Vals>
inline constexpr polynomial<std::common_type_t<decltype(Vals)...>, detail::fixed_length<sizeof...(Vals)>>
const_polynomial{Vals...};

template<auto ...Vals>
using non_type_sequence =
std::integer_sequence<std::common_type_t<decltype(Vals)...>, Vals...>;


} // namespace chao

namespace std {

template<typename T, typename U>
struct hash<chao::polynomial<T, U>> {
    constexpr hash() = default;
    constexpr hash(const hash&) = default;
    constexpr hash(hash&&) = default;
    constexpr hash& operator=(const hash&) = default;
    constexpr hash& operator=(hash&&) = default;
    ~hash() = default;

    constexpr std::size_t operator()(const chao::polynomial<T, U>& x) const noexcept {
        using index_type = typename chao::polynomial<T, U>::index_type;
        constexpr int shift_width_per_coeff = 3;
        constexpr int shift_max = sizeof(std::size_t) * (CHAR_BIT / sizeof(char));
        constexpr int shift_mask = shift_max - 1;
        std::size_t h = 0, b;

        for(index_type i = 0; i < x.get_poly().size(); i = x.get_poly().next_index(i)) {
            b = std::hash<T>{}(x.get_poly()[i]);
            h ^= (std::rotl(b, (shift_width_per_coeff * i) & shift_mask));
        }
        return h;
    }
};

}
