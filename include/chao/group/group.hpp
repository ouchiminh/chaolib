#pragma once
#include <type_traits>

namespace chao {

namespace group {

struct zero_type{};
struct one_type{};
struct id_type{};

inline constexpr zero_type zero{};
inline constexpr one_type one{};
inline constexpr id_type id{};
inline constexpr id_type identity{};

struct additive_tag {} additive;
struct multiplicative_tag {} multiplicative;

} // namespace group

template<class G, detail::expression I>
struct random_walk_base {
    virtual ~random_walk_base() = default;
    /**
     * @brief 
     * Proceed the first step of random walk.
     * @param g Base
     * @param x Target
     * @param alpha Variable to store how return value is generated.
     * @param beta Variable to store how return value is generated.
     * @return `G` Result of random walk. `g^beta * x^alpha` in multiplicative group, `g*beta + x*alpha` in additive group.
     */
    virtual G operator()(const G& g, const G& x, I& alpha, I& beta) const = 0;
    /**
     * @brief 
     * Proceed the first step of random walk.
     * @param y Previous result of random walk.
     * @param alpha Variable to store how return value is generated.
     * @param beta Variable to store how return value is generated.
     * @return `G` Result of random walk. `g^beta * x^alpha` in multiplicative group, `g*beta + x*alpha` in additive group.
     * @note This function is deterministic on the same `y`.
     */
    virtual G operator()(const G& y, I& alpha, I& beta) const = 0;
    virtual void reset(const G& g, const G& x) = 0;
};

template<auto GroupTag, class G, detail::expression I>
struct default_random_walk : public random_walk_base<G, I> {
    using int_type = I;
    using group_type = G;
    template<auto T>
    struct always_false : std::false_type {}; 

    std::vector<I> alpha, beta;
    std::vector<G> r;
    I order;
    std::hash<G> h;

    template<class Rnd, class ...Args>
    explicit default_random_walk(const G& g, const G& x, const I& order, int steps, std::in_place_type_t<Rnd>, Args&& ...rand_initializer)
        : order{order}
        , h{}
    {
        Rnd rnd(std::forward<Args>(rand_initializer)...);
        for (int i = 0; i < steps; ++i) {
            alpha.push_back(mod_abs<I>(rnd(), order));
            beta.push_back(mod_abs<I>(rnd(), order));
            r.push_back(group_op(g, x, alpha.back(), beta.back()));
        }
    }
    explicit default_random_walk(const G& g, const G& x, const I& order, int steps = 20)
        : default_random_walk(g, x, order, steps, std::in_place_type<chao::random_int_generator<std::mt19937_64, I>>, std::random_device{}())
    {}

    G operator()(const G& g, const G& x, I& a, I& b) const override {
        assert(alpha.size() == beta.size());
        chao::random_int_generator<std::mt19937_64, I> rnd(std::random_device{}());
        a = rnd() % order;
        b = 0;
        return group_op(g, x, a, b);
    }

    G operator()(const G& y, I& a, I& b) const override {
        assert(alpha.size() == beta.size());
        int index = hash2index(y);
        a += alpha[index];
        b += beta[index];
        a %= order;
        b %= order;
        // std::cerr << "\thash: " << hash << std::dec << "\tindex: " << index << "\ta: " << a << "\tb:" << b <<'\n';
        return group_op(y, r[index]);
    }
    G operator()(const G& y, const G& g, const G& x, I& a, I& b) const {
        assert(alpha.size() == beta.size());
        int index = hash2index(y);
        a += alpha[index];
        b += beta[index];
        a %= order;
        b %= order;
        // std::cerr << "\thash: " << hash << std::dec << "\tindex: " << index << "\ta: " << a << "\tb:" << b <<'\n';
        return group_op(g, x, a, b);
    }

    void reset(const G& g, const G& x) override {
        chao::random_int_generator<std::mt19937_64, I> rnd(std::random_device{}());
        size_t steps = alpha.size();
        alpha.clear();
        beta.clear();
        r.clear();
        for (size_t i = 0u; i < steps; ++i) {
            alpha.push_back(mod_abs<I>(rnd(), order));
            beta.push_back(mod_abs<I>(rnd(), order));
            r.push_back(group_op(g, x, alpha.back(), beta.back()));
        }
    }

    static G group_op(const G& g, const G& x, const I& a, const I& b) {
        if constexpr (std::same_as<decltype(GroupTag), group::additive_tag>) {
            return x * a + g * b;
        } else if constexpr (std::same_as<decltype(GroupTag), group::multiplicative_tag>) {
            return bi_pow(x, a) * bi_pow(g, b);
        } else {
            static_assert(always_false<GroupTag>::value, "GroupTag must be either additive_tag or multiplicative_tag.");
        }
    }
    static G group_op(const G& a, const G& b) {
        if constexpr (std::same_as<decltype(GroupTag), group::additive_tag>) {
            return a + b;
        } else if constexpr (std::same_as<decltype(GroupTag), group::multiplicative_tag>) {
            return a * b;;
        } else {
            static_assert(always_false<GroupTag>::value, "GroupTag must be either additive_tag or multiplicative_tag.");
        }
    }
    std::size_t hash2index(const G& y) const noexcept {
        auto hash = h(y);
        hash ^= std::rotl(hash, 17);
        hash ^= std::rotl(hash, 5);
        hash ^= std::rotr(hash, 9);
        hash ^= std::rotr(hash, 13);
        return hash % alpha.size();
    }

};

template<auto GroupTag, class G, detail::expression I>
struct random_walk;

/**
 * @brief Discrete logarithm problem solver using Pollard's rho algorithm.
 * @tparam G A type that satisfies group concept. 
 * @tparam I Integer type that is large enough to store the order of the group.
 * @tparam RandomWalk A function object that returns a group element randomly.
 * @param g A generator of the (sub)group.
 * @param x A group element in cyclic group generated by g.
 * @param order |G| = ord(G).
 * @param rw A function object.
 * @details This function is a implementation of Pollard's rho algorithm.
 * Time Complexity: O(sqrt(|G|)).
 * Space Complexity: O(1).
 */
template<class G, detail::expression I, class RandomWalk>
auto rho_dlp(const G& g, const G& x, const I& order, RandomWalk&& rw)
-> std::enable_if_t<
    std::is_base_of_v<random_walk_base<G, I>, std::decay_t<RandomWalk>>,
    I>
{
    I alpha, beta, alpha2, beta2, cnt = 0;
    G y, y2;
    RETRY:
    y2 = y = rw(g, x, alpha, beta);
    alpha2 = alpha;
    beta2 = beta;
    do {
        y = rw(y  , alpha, beta);
        y2 = rw(y2, alpha2, beta2);
        y2 = rw(y2, alpha2, beta2);
        // std::cerr << "y: " << y << "\ty2: " << y2 << "\talpha: " << alpha << "\tbeta: " << beta << "\talpha2: " << alpha2 << "\tbeta2: " <<beta2 << "\n";
        if (++cnt >= order) {
            rw.reset(g, x);
            cnt = 0;
            std::cerr << order << "reset\n";
        }
    } while (y != y2 || alpha == alpha2);
    std::cerr << (y == rw.group_op(g, x, alpha, beta)) << " ";
    std::cerr << (y2 == rw.group_op(g, x, alpha2, beta2)) << "\n";
    auto [d, l, _] = ex_gcd(expr_to_entity(alpha-alpha2), order);
    if (d != 1) {
        std::cerr << order << " failed for " << d << "\n";
        rw.reset(g, x);
        cnt = 0;
        goto RETRY;
    }
    return mod_abs<I>((beta2 - beta) * l, order);
}

/**
 * @brief Discrete logarithm problem solver using Pollard's rho algorithm.
 * @tparam GroupTag Either `group::additive` or `group::multiplicative`.
 * @tparam G A type that satisfies group concept. 
 * @tparam I Integer type that is large enough to store the order of the group.
 * @param g A generator of the (sub)group.
 * @param x A group element in cyclic group generated by g.
 * @param order |G| = ord(G).
 * @note This function uses default random walk function object.
 * @details This function is a implementation of Pollard's rho algorithm.
 * Time Complexity: O(sqrt(|G|)).
 * Space Complexity: O(1).
 */
template<auto GroupTag, class G, detail::expression I>
auto rho_dlp(const G& g, const G& x, const I& order) {
    return rho_dlp(g, x, order, default_random_walk<GroupTag, G, I>{g, x, order});
}

}