#pragma once
#include <concepts>
#include <stdexcept>
#include <type_traits>

#include "group.hpp"
#include "../mp_int.hpp"

namespace chao {

template <class T>
concept additive_group = requires(T a, T b) {
    { a + b } -> std::convertible_to<T>;
    { -a } -> std::convertible_to<T>;
};

template<detail::expression I, additive_group G, class RandomWalk>
constexpr auto rho_dlp(const G& g, const G& x, RandomWalk&& rw)
{
    return rho_dlp<I>(group::additive, g, x, std::forward<RandomWalk>(rw));
}

template<detail::expression I, additive_group G, class RandomWalk>
constexpr auto rho_dlp(group::additive_tag, const G& g, const G& x, RandomWalk&& rw)
-> std::enable_if_t<std::is_invocable_r_v<G, RandomWalk, G>, I>
{
    throw std::runtime_error("not implemented");
}


} // namespace chao
