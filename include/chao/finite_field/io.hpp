#pragma once
#include <numeric>
#include <format>
#include <istream>
#include <ostream>
#include <string>
#include <string_view>
#include <ranges>
#include <list>
#include <iterator>

#include "finite_field.hpp"

namespace chao {

template<auto Char, auto ...FFArgs>
std::string to_string(const finite_field<Char, FFArgs...>& elm, std::string_view root = "r") {
    using field = typename finite_field<Char, FFArgs...>::field_type;
    constexpr size_t deg = field::degree;
    const typename field::repr_t& repr = elm.get_representation();
    std::list<std::string> strlist;
    strlist.push_back(to_string(repr[0]));
    for (size_t i = 1; i < deg; ++i) {
        if (repr[i] == 0) continue;
        strlist.push_back(std::format("{}{}^{{{}}}", to_string(repr[i]), root, i));
    }

    return std::accumulate(
        std::next(strlist.rbegin()), strlist.rend(), strlist.back(),
        [](const std::string& a, const std::string& b) {
            return a + "+" + b;
        }
    );
}

template<auto Char, auto ...FFArgs>
std::ostream& operator<<(std::ostream& os, const finite_field<Char, FFArgs...>& elm) {
    return os << to_string(elm);
}

}
