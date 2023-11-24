#pragma once
#include <concepts>
#include <type_traits>

namespace chao {

template<template<class> class Cond, class Exception, class T>
concept except_for = Cond<T>::value && !std::is_same_v<T, Exception>;

template<class Exception, class T>
concept int_except_for = except_for<std::is_integral, T, Exception>;

static_assert(int_except_for<int, char>);
static_assert(!int_except_for<int, int>);

} // namespace chao
