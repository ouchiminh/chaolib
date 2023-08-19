#pragma once
#include <numeric>
#include <format>
#include <istream>
#include <ostream>
#include <string>
#include <string_view>
#include <sstream>
#include <ranges>
#include <regex>
#include <list>
#include <iterator>

#include "finite_field.hpp"

namespace chao {

template<auto Char, auto ...FFArgs>
[[nodiscard]]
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
    // 0次の項を消す
    if (strlist.size() != 1 && repr[0] == 0) {
        strlist.pop_front();
    }
    return std::accumulate(
        std::next(strlist.rbegin()), strlist.rend(), strlist.back(),
        [](const std::string& a, const std::string& b) {
            return a + "+" + b;
        }
    );
}

template<detail::ff_expr F>
[[nodiscard]]
auto from_string(const std::string& str, std::string_view root = "r")
-> typename F::field_type
{
    using field_type = typename F::field_type;
    using repr_t = typename field_type::repr_t;
    using underlying_type = typename field_type::underlying_type;

    // elm を + で分割
    std::regex nomial_splitter(R"(\+)");
    std::sregex_token_iterator first{str.begin(), str.end(), nomial_splitter, -1}, last;
    std::list<std::string> strlist{first, last};

    // strlistの各要素 を root で分割
    std::regex root_splitter(std::format("({})", root));
    // strlistの各要素をrootで分割したものを各要素の場所に挿入
    for (auto itr = strlist.begin(); itr != strlist.end();) {
        std::string str = *itr;
        std::sregex_token_iterator first{str.begin(), str.end(), root_splitter, -1}, last;
        itr = strlist.erase(itr);
        strlist.insert(itr, first, last);
    }
    repr_t repr{};
    size_t current_deg = 0;
    for(auto& str : strlist | std::ranges::views::reverse) {
        // str が /\{\^\d+\}/ にマッチする場合，current_deg を更新
        std::regex deg_regex(R"(\^\{(\d+)\})");
        std::smatch match;
        if (std::regex_match(str, match, deg_regex)) {
            current_deg = std::stoi(match[1]);
            if (current_deg >= field_type::degree) {
                throw std::out_of_range("degree is too large");
            }
            continue;
        }

        // str が '^' から始まっていない場合，current_deg に対応する係数を更新
        std::stringstream ss(str);
        underlying_type coef;
        ss >> coef;
        repr[current_deg++] = coef;
    }
    return field_type(repr);
}
template<auto Char, auto ...FFArgs>
[[nodiscard]]
finite_field<Char, FFArgs...> from_string(std::string_view str, std::string_view root = "r") {
    return from_string<finite_field<Char, FFArgs...>>(std::string(str), root);
}

template<auto Char, auto ...FFArgs>
std::ostream& operator<<(std::ostream& os, const finite_field<Char, FFArgs...>& elm) {
    return os << to_string(elm);
}

template<detail::ff_expr F>
std::istream& operator>>(std::istream& is, F& elm) {
    std::string str;
    is >> str;
    elm = from_string<F>(str);
    return is;
}

} // namespace chao