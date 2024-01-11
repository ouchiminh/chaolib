#pragma once
#include <climits>
#include <type_traits>
#include <utility>

#include "mp_int.hpp"

namespace chao {

template<class Rnd, unsigned int BitWidth>
class random_adaptor {
public:
    Rnd rnd;
    template<class ...Args>
    explicit random_adaptor(Args&& ...args) noexcept
        : rnd(std::forward<Args>(args)...)
    {}
    random_adaptor() = default;

    [[nodiscard]]
    auto operator()() noexcept
    -> mp_int<sign::mp_unsigned, BitWidth>
    {
        constexpr auto org_rnd_bit_size = sizeof(std::invoke_result_t<Rnd>) * 8;
        mp_int<sign::mp_unsigned, BitWidth> res(0);
        for(auto i = 0u; i < BitWidth / org_rnd_bit_size; ++i) {
            res <<= org_rnd_bit_size;
            res |= rnd();
        }
        return res;
    }
    [[nodiscard]]
    auto operator()(Rnd& r) noexcept
    -> mp_int<sign::mp_unsigned, BitWidth> {
        constexpr auto org_rnd_bit_size = sizeof(std::invoke_result_t<Rnd>) * 8;
        mp_int<sign::mp_unsigned, BitWidth> res(0);
        for(auto i = 0u; i < BitWidth / org_rnd_bit_size; ++i) {
            res <<= org_rnd_bit_size;
            res |= r();
        }
        return res;
    }
};

template<class Rnd, class T, class = void>
class random_int_generator;

template<class Rnd, class T>
class random_int_generator<Rnd, T, std::enable_if_t<std::is_base_of_v<detail::expression_base, T>>> : public random_adaptor<Rnd, detail::bit_length_v<T>>
{
public:
    template<class ...Args>
    explicit random_int_generator(Args&& ...args)
        : random_adaptor<Rnd, detail::bit_length_v<T>>(std::forward<Args>(args)...)
    {}
    random_int_generator() = default;
};

template<class Rnd, class T>
class random_int_generator<Rnd, T, std::enable_if_t<std::is_integral_v<T>>> : public Rnd
{
public:

    using Rnd::operator();

    template<class ...Args>
    explicit random_int_generator(Args&& ...args)
        : Rnd(std::forward<Args>(args)...)
    {}
    random_int_generator() = default;
    [[nodiscard]]
    T operator()(Rnd& r) noexcept {
        return (T)r();
    }
};

/**
 * @brief random_int_distributer that generates random integer in range of [a, b) based on the random engine passed in operator()
 * @param T type of the result type. ex) int, mp_int
*/
template<detail::expression T>
class random_int_distributer {
public:
    using int_type = std::remove_cvref_t<T>;
    using result_type = int_type;

    random_int_distributer()
        : random_int_distributer(0, detail::sign_v<int_type> == sign::mp_signed ? ((int_type)1 << (detail::bit_length_v<T> - 2)) - 1 : ~(int_type)0)
    {}
    random_int_distributer(int_type a, int_type b)
        : min_(std::min(a, b))
        , max_(std::max(a, b))
        , range_(max_ - min_)
    {}
    template<class Rnd>
    [[nodiscard]]
    auto operator()(Rnd&& rnd) const
    -> std::enable_if_t<std::is_invocable_r_v<int_type, Rnd>, int_type>
    {
        // https://www.pcg-random.org/posts/bounded-rands.html
        // int_type x, r;
        // do {
        //     x = rnd();
        //     r = x % range_;
        // } while ((x-=r) > -range_);
        // return r + min_;
        const int_type range = max_ - min_;
        int_type t = (-range) % range;
        while(true) {
            int_type r = rnd();
            if (r >= t)
                return (r % range) + min_;
        }
    }
private:
    int_type min_, max_;
    int_type range_;
};

}
