#pragma once

#include "modint.hpp"
#include "chao/mp_int/convertion.hpp"

#include <string>
#include <string_view>
#include <istream>
#include <ostream>

namespace chao {

template<class Mod>
std::string to_string(const modint<Mod>& value) {
    using std::to_string;
    return to_string(value.get());
}

template<class Mod>
std::ostream& operator<<(std::ostream& os, const modint<Mod>& value) {
    return os << to_string(value);
}

template<class Mod>
std::istream& operator>>(std::istream& is, modint<Mod>& value) {
    typename modint<Mod>::int_type internal;
    is >> internal;
    value = internal;
    return is;
}
}
