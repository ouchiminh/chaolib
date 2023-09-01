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

}
