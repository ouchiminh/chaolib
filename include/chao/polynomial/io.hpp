#pragma once
#include <istream>
#include <ostream>

#include "polynomial.hpp"

namespace chao {

template<class T, class U>
std::ostream& operator<<(std::ostream& os, const ::chao::polynomial<T, U>& p)
{
    os << p.get_str();
    return os;
}

template<class T, class U>
std::istream& operator>>(std::istream& is, ::chao::polynomial<T, U>& p)
{
    std::string str;
    is >> str;
    p.set_poly(str);
    return os;
}

}
