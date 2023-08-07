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
#include <string>
#include <string_view>
#include <vector>
#include <format>
#include <list>
#include <stack>
#include <iostream>
#include <sstream>
#include <algorithm>
#include <stdarg.h>
#include <regex>

#include "../mp_int/math.hpp"

namespace chao {


template<typename T,typename U=int>
class polynomial
{
public:
	static constexpr int THRESHOLD_KARATSUBA = 20;
	polynomial();
	polynomial(const polynomial<T,U> &);
	polynomial(const std::vector<T> &);
	polynomial(std::vector<T> &&);
	polynomial(const T &);
	polynomial diff()const;
	polynomial i_integ(const T &)const;
	T d_integ(const T &,const T &)const;
	polynomial & to_monique()const;
	static polynomial variable();
	static polynomial monomial(const int,const T &);
	static polynomial constant(const T &);

	polynomial operator+(const polynomial<T,U> &)const;
	polynomial operator+(const T &)const;
	polynomial & operator+=(const polynomial<T,U> &);
	polynomial & operator+=(const T &);
	polynomial operator-(const polynomial<T,U> &)const;
	polynomial operator-(const T &)const;
	polynomial operator-()const;
	polynomial & operator-=(const polynomial<T,U> &);
	polynomial & operator-=(const T &);
	polynomial operator*(const polynomial<T,U> &)const;
	polynomial operator*(const T &)const;
	polynomial & operator*=(const polynomial<T,U> &);
	polynomial operator^(const U &)const;
	polynomial & operator^=(U);
	polynomial operator/(const polynomial<T,U> &)const;
	polynomial operator/(const T &)const;
	polynomial & operator/=(const polynomial<T,U> &);
	polynomial operator%(const polynomial<T,U> &)const;
	polynomial & operator%=(const polynomial<T,U> &);
	polynomial & operator=(const polynomial<T,U> &);
	polynomial & operator=(const T &);
	bool operator==(const polynomial<T,U> &)const;
	bool operator==(const T &)const;
	bool operator!=(const polynomial<T,U> &)const;
	bool operator!=(const T &)const;
	T operator()(const T &)const;
	const T& operator[](const U &) const;
	T& operator[](const U &);

	int degree()const;
	std::vector<T>& get_poly() noexcept;
	const std::vector<T>& get_poly()const noexcept;
	void set_poly(const std::vector<T> &);
	void set_poly(const std::string& poly, std::string_view variable = "x");
	std::string get_str(std::string_view variable = "x")const;
	bool is_factor(const polynomial<T,U> &)const;
private:
	std::vector<T> cefs_;
	inline static long long _count = 0;
};

template<typename T,typename U>
polynomial<T,U> operator+(const T & x,const polynomial<T,U> & y)
{
	return y+x;
}

template<typename T,typename U>
polynomial<T,U> operator-(const T & x,const polynomial<T,U> & y)
{
	return -y+x;
}

template<typename T,typename U>
polynomial<T,U> operator*(const T & x,const polynomial<T,U> & y)
{
	return y*x;
}

template<typename T,typename U>
polynomial<T,U> polynomial<T,U>::variable()
{
	std::vector<T> ary(2);
	ary[0] = 0;
	ary[1] = 1;
	return polynomial(ary);
}

template<typename T,typename U>
polynomial<T,U> polynomial<T,U>::monomial(const int degree,const T & cef)
{
	_count++;
	std::vector<T> ary(degree+1,0);
	ary[degree] = cef;
	return polynomial(ary);
}

template <typename T, typename U>
inline polynomial<T, U> polynomial<T, U>::constant(const T & coef)
{
    return polynomial(coef);
}

template<typename T,typename U>
polynomial<T,U>::polynomial(const std::vector<T> & ary)
{
	_count++;
	cefs_ = std::vector<T>(ary);
	while(cefs_.back() == 0 && cefs_.size() > 1)
	{
		cefs_.pop_back();
	}
}

template <typename T, typename U>
inline polynomial<T, U>::polynomial(std::vector<T> && ary)
{
	_count++;
	while (ary.back() == 0 && ary.size() > 1)
	{
		ary.pop_back();
	}
	cefs_ = std::move(ary);
}

template<typename T,typename U>
polynomial<T,U>::polynomial(const polynomial<T,U> & poly)
{
	_count++;
	cefs_ = std::vector<T>(poly.cefs_);
	while(poly.cefs_.back() == 0 && poly.cefs_.size() > 1)
	{
		cefs_.pop_back();
	}
}

template<typename T,typename U>
polynomial<T,U>::polynomial(const T & val)
{
	cefs_.clear();
	cefs_.push_back(val);
}

template<typename T,typename U>
polynomial<T,U>::polynomial()
{
	cefs_ = std::vector<T>(1);
	cefs_[0] = 0;
}

template<typename T,typename U>
polynomial<T,U> polynomial<T,U>::diff()const
{
	const int size = cefs_.size();
	std::vector<T> ary(size-1);
	int i;
	for(i = 1;i < size;i++)
	{
		ary[i-1] = cefs_[i]*i;
	}
	return polynomial(ary);
}

template<typename T,typename U>
polynomial<T,U> polynomial<T,U>::i_integ(const T & c)const
{
	const int size = cefs_.size();
	std::vector<T> ary(size+1);
	int i;
	for(i = 0;i < size;i++)
	{
		ary[i+1] = cefs_[i]/(i+1);
	}
	ary[0] = c;
	return polynomial(ary);
}

template<typename T,typename U>
T polynomial<T,U>::d_integ(const T & start,const T & end)const
{
	polynomial integ = (*this).i_integ(0);
	return integ(end) - integ(start);
}

template<typename T,typename U>
polynomial<T,U> & polynomial<T,U>::to_monique()const
{
	return *this / cefs_[cefs_.size()-1];
}

template<typename T,typename U>
polynomial<T,U> polynomial<T,U>::operator+(const polynomial<T,U> & y)const
{
	polynomial poly = polynomial(*this);
	poly += y;
	return poly;
}

template<typename T,typename U>
polynomial<T,U> polynomial<T,U>::operator+(const T & y)const
{
	polynomial poly = polynomial(*this);
	poly += polynomial(y);
	return poly;
}

template<typename T,typename U>
polynomial<T,U> & polynomial<T,U>::operator+=(const polynomial<T,U> & y)
{
	const int xsize = cefs_.size();
	const int ysize = y.cefs_.size();
	if(xsize < ysize)
	{
		cefs_.resize(ysize);
	}
	int i;
	for(i = 0;i < ysize;i++)
	{
		cefs_[i] += y.cefs_[i];
	}
	while(cefs_.back() == 0 && cefs_.size() > 1)
	{
		cefs_.pop_back();
	}
	return *this;
}

template<typename T,typename U>
polynomial<T,U> & polynomial<T,U>::operator+=(const T & y)
{
	cefs_[0] += y;
	return *this;
}

template<typename T,typename U>
polynomial<T,U> polynomial<T,U>::operator-(const polynomial<T,U> & y)const
{
	polynomial poly = polynomial(*this);
	poly -= y;
	return poly;
}

template<typename T,typename U>
polynomial<T,U> polynomial<T,U>::operator-(const T & y)const
{
	polynomial poly = polynomial(*this);
	poly -= polynomial(y);
	return poly;
}

template<typename T,typename U>
polynomial<T,U> polynomial<T,U>::operator-()const
{
	const int size = cefs_.size();
	std::vector<T> ary(size);
	int i;
	for(i = 0;i < size;i++)
	{
		ary[i] = -cefs_[i];
	}
	polynomial poly = polynomial(ary);
	return poly;
}

template<typename T,typename U>
polynomial<T,U> & polynomial<T,U>::operator-=(const T & y)
{
	cefs_[0] -= y;
	return *this;
}

template<typename T,typename U>
polynomial<T,U> & polynomial<T,U>::operator-=(const polynomial<T,U> & y)
{
	const int xsize = cefs_.size();
	const int ysize = y.cefs_.size();
	if(xsize < ysize)
	{
		cefs_.resize(ysize);
	}
	int i;
	for(i = 0;i < ysize;i++)
	{
		cefs_[i] -= y.cefs_[i];
	}
	while(cefs_.back() == 0 && cefs_.size() > 1)
	{
		cefs_.pop_back();
	}
	return *this;
}

template<typename T,typename U>
polynomial<T,U> polynomial<T,U>::operator*(const polynomial<T,U> & y)const
{
	polynomial poly = polynomial(*this);
	poly *= y;
	return poly;
}

template<typename T,typename U>
polynomial<T,U> polynomial<T,U>::operator*(const T & val)const
{
	polynomial poly = polynomial(*this);
	poly *= polynomial(val);
	return poly;
}

template<typename T,typename U>
polynomial<T,U> & polynomial<T,U>::operator*=(const polynomial<T,U> & y)
{
	const int xsize = cefs_.size();
	const int ysize = y.cefs_.size();
	std::vector<T> ary(xsize+ysize-1,0);
	if(xsize > THRESHOLD_KARATSUBA && ysize > THRESHOLD_KARATSUBA)
	{
		if(xsize*2 >= ysize && ysize*2 > xsize)
		{
			int half = xsize/2;
			typename std::vector<T>::iterator itx = cefs_.begin();
			polynomial x1p = polynomial(std::vector<T>(itx,itx+half));
			polynomial x2p = polynomial(std::vector<T>(itx+half,cefs_.end()));
			polynomial y1p = polynomial(std::vector<T>(y.cefs_.begin(),y.cefs_.begin()+half));
			polynomial y2p = polynomial(std::vector<T>(y.cefs_.begin()+half,y.cefs_.end()));
			std::vector<T> a = (x1p*y1p).get_poly();
			std::vector<T> b = ((x2p-x1p)*(y2p-y1p)).get_poly();
			std::vector<T> c = (x2p*=y2p).get_poly();
			int i;
			const int la = a.size();
			for(i = 0;i < la;i++)
			{
				ary[i] += a[i];
				ary[i+half] += a[i];
			}
			const int lb = b.size();
			for(i = 0;i < lb;i++)
			{
				ary[i+half] -= b[i];
			}
			const int lc = c.size();
			for(i = 0;i < lc;i++)
			{
				ary[i+half] += c[i];
				ary[i+half*2] += c[i];
			}
		}
		else if(ysize*2 <= xsize)
		{
			int half = xsize/2;
			typename std::vector<T>::iterator itx = cefs_.begin();
			std::vector<T> x1 = std::vector<T>(itx,itx+half);
			std::vector<T> x2 = std::vector<T>(itx+half,cefs_.end());
			polynomial x1p = polynomial(x1);
			polynomial x2p = polynomial(x2);
			std::vector<T> a = (x1p*y).get_poly();
			std::vector<T> b = (x2p*y).get_poly();
			int i;
			const int la = a.size();
			for(i = 0;i < la;i++)
			{
				ary[i] += a[i];
			}
			const int lb = b.size();
			for(i = 0;i < lb;i++)
			{
				ary[i+half] += b[i];
			}
		}
		else
		{
			int half = ysize/2;
			std::vector<T> y1 = std::vector<T>(y.cefs_.begin(),y.cefs_.begin()+half);
			std::vector<T> y2 = std::vector<T>(y.cefs_.begin()+half,y.cefs_.end());
			polynomial y1p = polynomial(y1);
			polynomial y2p = polynomial(y2);
			std::vector<T> a = ((*this)*y1p).get_poly();
			a.resize(half*2,0);
			std::vector<T> b = ((*this)*y2p).get_poly();
			b.resize(ysize,0);
			int i;
			const int la = a.size();
			for(i = 0;i < la;i++)
			{
				ary[i] += a[i];
			}
			const int lb = b.size();
			for(i = 0;i < lb;i++)
			{
				ary[i+half] += b[i];
			}
		}
	}
	else
	{
		int i,j;
		for(i = 0;i < xsize;i++)
		{
			for(j = 0;j < ysize;j++)
			{
				ary[i+j] += cefs_[i]*y.cefs_[j];
			}
		}
	}
	cefs_ = std::move(ary);
	return *this;
}

template<typename T,typename U>
polynomial<T,U> polynomial<T,U>::operator^(const U & index)const
{
	polynomial poly = polynomial(*this);
	poly ^= index;
	return poly;
}

template<typename T,typename U>
polynomial<T,U> & polynomial<T,U>::operator^=(U index)
{
	return *this = bi_pow(*this, index);
}

template<typename T,typename U>
polynomial<T,U> polynomial<T,U>::operator/(const polynomial<T,U> & y)const
{
	polynomial poly = polynomial(*this);
	poly /= y;
	return poly;
}

template<typename T,typename U>
polynomial<T,U> polynomial<T,U>::operator/(const T & val)const
{
	polynomial poly = polynomial(*this);
	poly /= polynomial(val);
	return poly;
}

template<typename T,typename U>
polynomial<T,U> & polynomial<T,U>::operator/=(const polynomial<T,U> & y)
{
	const int xsize = cefs_.size();
	const int ysize = y.cefs_.size();
	if(xsize < ysize)
	{
		*this = polynomial(T(0));
		return *this;
	}
	const int deg = ysize-1;
	const int loop = xsize-deg;
	std::vector<T> ary(loop);
	polynomial poly_ = polynomial(*this);
	int i;
	for(i = loop-1;i >= 0;i--)
	{
		ary[i] = (poly_.cefs_[i+deg])/(y.cefs_[deg]);
		poly_ -= polynomial::monomial(i,1)*y*ary[i];
	}
	cefs_ = std::vector<T>(ary);
	return *this;
}

template<typename T,typename U>
polynomial<T,U> polynomial<T,U>::operator%(const polynomial<T,U> & y)const
{
	polynomial poly = polynomial(*this);
	poly %= y;
	return poly;
}

template<typename T,typename U>
polynomial<T,U> & polynomial<T,U>::operator%=(const polynomial<T,U> & y)
{
	const int xsize = cefs_.size();
	const int ysize = y.cefs_.size();
	if(xsize < ysize)
	{
		return *this;
	}
	const int deg = ysize-1;
	const int loop = xsize-deg;
	std::vector<T> ary(loop);
	polynomial poly_ = polynomial(*this);
	int i;
	for(i = loop-1;i >= 0;i--)
	{
		ary[i] = (poly_.cefs_[i+deg])/(y.cefs_[deg]);
		poly_ -= polynomial::monomial(i,1)*y*ary[i];
	}
	*this = poly_;
	return *this;
}

template<typename T,typename U>
polynomial<T,U> & polynomial<T,U>::operator=(const polynomial<T,U> & y)
{
	cefs_.clear();
	int i;
	const int ysize = y.cefs_.size();
	for(i = 0;i < ysize;i++)
	{
		cefs_.push_back(y.cefs_[i]);
	}
	while(cefs_.back() == 0 && cefs_.size() > 1)
	{
		cefs_.pop_back();
	}
	return *this;
}

template<typename T,typename U>
polynomial<T,U> & polynomial<T,U>::operator=(const T & val)
{
	cefs_.clear();
	cefs_.push_back(val);
	return *this;
}

template<typename T,typename U>
bool polynomial<T,U>::operator==(const polynomial<T,U> & y)const
{
	return cefs_ == y.cefs_;
}

template<typename T,typename U>
bool polynomial<T,U>::operator!=(const polynomial<T,U> & y)const
{
	return cefs_ != y.cefs_;
}

template<typename T,typename U>
bool polynomial<T,U>::operator==(const T & y)const
{
	return cefs_ == std::vector<T>(1,y);
}

template<typename T,typename U>
bool polynomial<T,U>::operator!=(const T & y)const
{
	return cefs_ != std::vector<T>(1,y);
}

template<typename T,typename U>
T polynomial<T,U>::operator()(const T & x)const
{
	T val = 0;
	T expx = 1;
	int i;
	const int size = cefs_.size();
	for(i = 0;i < size;i++)
	{
		val += cefs_[i]*expx;
		expx *= x;
	}
	return val;
}

template<typename T,typename U>
int polynomial<T,U>::degree()const
{
	return cefs_.size()-1;
}

template <typename T, typename U>
inline std::vector<T> &polynomial<T, U>::get_poly() noexcept 
{
	return cefs_;
}

template <typename T, typename U>
inline const std::vector<T> &polynomial<T, U>::get_poly() const noexcept
{
	return cefs_;
}

template<typename T,typename U>
void polynomial<T,U>::set_poly(const std::vector<T> & ary)
{
	cefs_ = ary;
	while(cefs_.back() == 0 && cefs_.size() > 1)
	{
		cefs_.pop_back();
	}
}

template <typename T, typename U>
inline void polynomial<T, U>::set_poly(const std::string& poly, std::string_view variable)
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
	size_t exp;

	// strlist の各要素ごとに係数と指数を取得
	std::vector<T> ary;
	std::stringstream ss;
	for (const auto& str : strlist)
	{
		// 係数を取得
		std::smatch coef_match;
		if (!std::regex_search(str, coef_match, coef_re)) throw std::invalid_argument("invalid polynomial: invalid coefficient");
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
			exp = std::stoull(exp_match[1].str());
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
		ary[exp] = coef;
	}
	set_poly(ary);
}

template<typename T,typename U>
bool polynomial<T,U>::is_factor(const polynomial<T,U> & y)const
{
	return *this == ((*this)/y)*y && (*this)%y == 0;
}

template<typename T,typename U>
std::string polynomial<T, U>::get_str(std::string_view variable) const
{
	std::stringstream ss;
	const int degree = this->degree();
	std::list<std::string> strlist;
	// 係数を受け取り文字列に変換するラムダ式
	auto coef2str = [&ss](const T& coef)
	{
		ss.str("");
		// cefs[0]を文字列に変換し，1文字より多い場合は前後に括弧をつける
		ss << coef;
		if (ss.str().size() > 1)
		{
			ss.str("(" + ss.str() + ")");
		}
	};

	// 0次しかない場合 または 0次の項が0以外の場合
	if (degree == 0 || cefs_[0] != 0)
	{
		coef2str(cefs_[0]);
		strlist.push_back(ss.str());
	}

	// 1次以上の項について，0でない項のみをstrlistに追加する
	for(U i = 1;i <= degree;i++)
	{
		if (cefs_[i] == T(0)) continue;
		coef2str(cefs_[i]);
		// 変数をつける
		ss << variable << "^{" << i << "}";
		strlist.push_back(ss.str());
	}
	ss.str("");
	// strlistの要素をすべて結合する
	return std::accumulate(
		std::next(strlist.rbegin()),
		strlist.rend(),
		strlist.back(),
		[](const std::string & a, const std::string & b) { return a + "+" + b; }
	);

}


} // namespace chao
