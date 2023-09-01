#pragma once
#include <cassert>
#include <iostream>
#include <vector>
#include "ouchitest/ouchitest.hpp"

#include "chao/modint.hpp"
#include "chao/mp_int.hpp"
#include "chao/finite_field.hpp"
#include "chao/group.hpp"

namespace dlp {

template<chao::detail::ff_expr G>
struct additive_gf_random_walk : chao::random_walk_base<G, chao::mod<G::field_type::characteristic>> {
    using field_type = typename G::field_type;
    using modint = chao::modint<chao::mod<G::characteristic>>;

    /**
     * @brief Construct a new random walk object
     * @tparam Rnd Random number generator type that has operator() and returns a modint element. 
     */
    template<class Rnd, class ...Args>
    explicit additive_gf_random_walk(int steps, std::in_place_type_t<Rnd>, Args&& ...rand_initializer)
        : alpha(steps)
        , beta(steps)
        , h{}
    {
        Rnd rnd(std::forward<Args>(rand_initializer)...);
        for (int i = 0; i < steps; ++i) {
            alpha[i] = rnd();
            beta[i] = rnd();
        }
    }
    additive_gf_random_walk(int steps = 20)
        : additive_gf_random_walk(steps, std::in_place_type<chao::random_int_generator<std::mt19937_64, typename modint::int_type>>, std::random_device{}())
    {}


    G operator()(const G& g, const G& x, modint& a, modint& b) const override {
        assert(alpha.size() == beta.size());
        a = (modint)std::random_device{}();
        b = (modint)std::random_device{}();
        return x * a.get() + g * b.get();
    }

    G operator()(const G& y, const G& g, const G& x, modint& a, modint& b) const override {
        assert(alpha.size() == beta.size());
        auto hash = h(y);
        hash ^= hash >> 3;
        hash ^= std::rotl(hash, 5);
        hash ^= std::rotl(hash, 8);
        hash ^= std::rotl(hash, 5);
        hash ^= std::rotl(hash, 8);
        hash ^= std::rotr(hash, 3);
        hash ^= std::rotr(hash, 4);
        hash ^= std::rotr(hash, 3);
        hash ^= std::rotr(hash, 4);
        hash ^= hash >> 3;
        // hash : int max = index : step
        // index * int max = hash * step
        // index = hash * step / int max
        int index = (int)((double)alpha.size() / (double)std::numeric_limits<decltype(hash)>::max() * hash);
        // int index = hash % alpha.size();
        a += alpha[index];
        b += beta[index];
        return x * a.get() + g * b.get();
    }

    std::vector<modint> alpha, beta;
    std::hash<G> h;
};

} // namespace dlp

OUCHI_TEST_CASE(test_finite_field_dlp) {
    using mod = chao::mod<181>;
    using gf = chao::finite_field<181, 2,1>;
    gf g, x;
    chao::modint<mod> exp;
    exp = std::random_device{}();
    g = 1;
    x = exp.get()*g;
    auto lambda = chao::rho_dlp(chao::group::additive, g, x, mod{}, dlp::additive_gf_random_walk<gf>{100});
    OUCHI_REQUIRE_EQUAL(lambda, exp);
}
