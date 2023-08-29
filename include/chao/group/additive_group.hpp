#pragma once
#include <concepts>
#include <type_traits>

#include "../mp_int.hpp"

namespace chao {

template <class T>
concept additive_group = requires(T a, T b) {
    { a + b } -> std::convertible_to<T>;
    { -a } -> std::convertible_to<T>;
};

struct dlp {
    template<detail::expression I, additive_group G, class RandomWalk>
    static constexpr auto rho(const G& base, const G& x, RandomWalk&& rnd)
    -> std::enable_if_t<std::is_invocable_r_v<G, RandomWalk, G>, I>;

};

}
