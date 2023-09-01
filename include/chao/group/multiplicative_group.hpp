#pragma once
#include <concepts>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "group.hpp"
#include "../mp_int.hpp"

#include "../modint.hpp"

namespace chao {

template <class T>
concept multiplicative_group = requires(T a, T b) {
    { a + b } -> std::convertible_to<T>;
    { -a } -> std::convertible_to<T>;
};

template<multiplicative_group G, detail::expression I>
struct random_walk<group::multiplicative, G, I> : public default_random_walk<group::multiplicative, G, I>{
    template<class ...Args>
    explicit random_walk(Args&& ...args)
        : default_random_walk_base<G, I>(std::forward<Args>(args)...)
    {}
};

} // namespace chao
