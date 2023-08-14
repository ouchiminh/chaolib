#pragma once

#include "modint.hpp"
#include "chao/mp_int/conversion.hpp"

#include <istream>
#include <ostream>
#include <sstream>
#include <string>
#include <string_view>

namespace chao {

template<detail::derived_from_mod_type Mod>
std::string to_string(const modint<Mod>& value) {
    using std::to_string;
    return to_string(value.get());
}
template<detail::derived_mod_expr Modint>
Modint from_string(const std::string& str) {
    typedef typename Modint::int_type int_type;
    int_type value;
    std::stringstream ss(str);
    ss >> value;
    return Modint(value);
}

template<detail::derived_from_mod_type Mod>
std::ostream& operator<<(std::ostream& os, const modint<Mod>& value) {
    return os << to_string(value);
}

template<detail::derived_from_mod_type Mod>
std::istream& operator>>(std::istream& is, modint<Mod>& value) {
    typename modint<Mod>::int_type internal;
    is >> internal;
    value = internal;
    return is;
}
}
