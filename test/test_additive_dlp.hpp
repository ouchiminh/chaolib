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
struct random_walk_in_gf : chao::random_walk_base<G, chao::mod<G::field_type::order>> {
    using field_type = typename G::field_type;
    using modint = chao::modint<chao::mod<field_type::order>>;

    /**
     * @brief Construct a new random walk object
     * @tparam Rnd Random number generator type that has operator() and returns a modint element. 
     */
    template<class Rnd, class ...Args>
    explicit random_walk_in_gf(int steps, std::in_place_type_t<Rnd>, Args&& ...rand_initializer)
        : alpha(steps)
        , beta(steps)
        , h{}
    {
        Rnd rnd(std::forward<Args>(rand_initializer)...);
        for (int i = 0; i < steps; ++i) {
            alpha[i] = rnd();
            beta[i] = rnd();
            std::cerr << i << ':' << alpha[i] << ' ' << beta[i] << "\n";
        }
    }
    random_walk_in_gf()
        : random_walk_in_gf(20, std::in_place_type<chao::random_int_generator<std::mt19937_64, typename modint::int_type>>, std::random_device{}())
    {}


    G operator()(const G& g, const G& x, modint& a, modint& b) const override {
        assert(alpha.size() == beta.size());
        a = alpha[0];
        b = beta[0];
        return x * a.get() + g * b.get();
    }

    G operator()(const G& y, const G& g, const G& x, modint& a, modint& b) const override {
        assert(alpha.size() == beta.size());
        modint hash((typename modint::int_type)h(y));
        // hash : int max = index : step
        // index * int max = hash * step
        // index = hash * step / int max
        std::cerr << hash << "\n";
        a += alpha[(int)hash.get()];
        b += beta[(int)hash.get()];
        return x * a.get() + g * b.get();
    }

    std::vector<modint> alpha, beta;
    std::hash<G> h;
};

} // namespace dlp

OUCHI_TEST_CASE(test_finite_field_dlp) {
    using gf5_3 = chao::finite_field<5, 3,3,0,1>;
    gf5_3 g, x;
    chao::modint<chao::mod<gf5_3::order>> exp;
    exp = 17;
    g = gf5_3::primitive_element();
    x = exp.get()*g;
    auto lambda = chao::rho_dlp(chao::group::additive, g, x, chao::mod<gf5_3::order>{}, dlp::random_walk_in_gf<gf5_3>{});
    OUCHI_REQUIRE_EQUAL(lambda, exp);
}
