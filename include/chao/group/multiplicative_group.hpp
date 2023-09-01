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
struct random_walk<group::multiplicative, G, I> : public random_walk_base<G, I>{
    using int_type = I;
    using group_type = G;

    std::vector<I> alpha, beta;
    I order;
    std::hash<G> h;

    template<class Rnd, class ...Args>
    explicit random_walk(int steps, const I& order, std::in_place_type_t<Rnd>, Args&& ...rand_initializer)
        : order{order}
        , h{}
    {
        Rnd rnd(std::forward<Args>(rand_initializer)...);
        for (int i = 0; i < steps; ++i) {
            alpha.emplace_back(rnd() % order);
            beta.emplace_back(rnd() % order);
        }
    }
    explicit random_walk(int steps, const I& order)
        : random_walk(steps, order, std::in_place_type<chao::random_int_generator<std::mt19937_64, I>>, std::random_device{}())
    {}

    G operator()(const G& g, const G& x, I& a, I& b) const override {
        assert(alpha.size() == beta.size());
        std::random_device r;
        a = r() % order;
        b = r() % order;
        return chao::bi_pow(x, a) * chao::bi_pow(g, b);
    }

    G operator()(const G& y, const G& g, const G& x, I& a, I& b) const override {
        assert(alpha.size() == beta.size());
        auto hash = h(y);
        // std::cerr << "rvalue: " << y << std::hex << "\trhash: " << hash;
        hash ^= hash >> 3;
        hash ^= std::rotl(hash, 5);
        hash ^= std::rotl(hash, 8);
        hash ^= std::rotl(hash, 5);
        hash ^= std::rotl(hash, 8);
        hash ^= std::rotr(hash, 3);
        hash ^= std::rotr(hash, 4);
        hash ^= std::rotr(hash, 3);
        hash ^= std::rotr(hash, 4);
        hash ^= std::rotr(hash, 15);
        /* hash : int max = index : step
         * index * int max = hash * step
         * index = hash * step / int max
         */
        int index = (int)((double)alpha.size() / (double)std::numeric_limits<decltype(hash)>::max() * hash);
        a += alpha[index];
        b += beta[index];
        a %= order;
        b %= order;
        // std::cerr << "\thash: " << hash << std::dec << "\tindex: " << index << "\ta: " << a << "\tb:" << b <<'\n';
        return bi_pow(x, a) * bi_pow(g, b);
    }

    void reset() override {
        std::random_device r;
        for (auto& i : alpha) i = r() % order;
        for (auto& i : beta) i = r() % order;
    }
};

} // namespace chao
