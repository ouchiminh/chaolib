#pragma once

#include <algorithm>
#include <concepts>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>

#include "../mp_int.hpp"

namespace chao {

namespace detail{
template<int L>
struct fixed_length {
    static constexpr int length = L;
    typedef int index_type;
};

template<class T>
struct index_type_of;

template<int L>
struct index_type_of<fixed_length<L>> {
    using type = int;
};
template<expression T>
struct index_type_of<T> {
    using type = std::remove_cvref_t<decltype(::chao::expr_to_entity(std::declval<T>()))>;
};

template<class T>
using index_type_of_t = typename index_type_of<T>::type;

} // namespace detail

template<class, class>
class coefficients;

template<class T,  int L>
class coefficients<T, detail::fixed_length<L>>{
public:
    using value_type = T;
    using index_type = detail::index_type_of_t<detail::fixed_length<L>>;
    using container_type = std::array<value_type, L>;
    using U = detail::fixed_length<L>;

    constexpr coefficients()
        : coefs_{}
        , degree_(0)
    {}
    constexpr coefficients(const coefficients&) = default;
    constexpr coefficients(coefficients&&) = default;
    constexpr coefficients& operator=(const coefficients&) = default;
    constexpr coefficients& operator=(coefficients&&) = default;
    constexpr ~coefficients() = default;

    template<class ...Args>
    explicit constexpr coefficients(std::in_place_t, Args&& ...args)
        : coefs_(std::forward<Args>(args)...)
    {
        find_degree(L - 1);
    }
    explicit constexpr coefficients(std::initializer_list<T>&& il) {
        if (il.size() > L) throw std::runtime_error("initializer list too long");
        std::copy(il.begin(), il.end(), coefs_.begin());
        find_degree(il.size() - 1);
    }

    constexpr size_t raw_size() const noexcept {
        return coefs_.size();
    }
    constexpr index_type size() const noexcept {
        return degree_ + 1;
    }
    constexpr index_type degree() const noexcept {
        return degree_;
    }

    constexpr const value_type& front() const {
        return coefs_.front();
    }
    constexpr const value_type& back() const {
        return coefs_.at(degree_);
    }

    constexpr std::pair<index_type, value_type> next_term(index_type i = index_type(-1)) const noexcept {
        using std::to_string;
        ++i;
        while(i < degree() && coefs_.at(i) == zero) ++i;
        return {i, coefs_.at(i)};
    }
    constexpr index_type next_index(index_type i = index_type(-1)) const {
        ++i;
        while(i < size() && coefs_.at(i) == zero) ++i;
        return i;
    }

    constexpr const value_type& operator[](const index_type& i) const noexcept {
        if (i < size()) return coefs_[i];
        return zero;
    }

    constexpr const value_type& assign_at(index_type i, const value_type& v) {
        coefs_.at(i) = v;
        if(i >= degree()) {
            find_degree(i);
        }
        return coefs_[i];
    }
    constexpr const value_type& add_to(index_type i, const value_type& v) {
        coefs_.at(i) += v;
        if(i >= degree_) find_degree(i);
        return coefs_[i];
    }

    constexpr void resize(index_type n, const value_type& v = value_type{}) {
        if (n >= (index_type)raw_size()) throw std::runtime_error("cannot resize fixed length coefficients");
        if (n > size()) {
            std::fill(coefs_.begin() + size(), coefs_.begin() + n, v);
        }
        degree_ = std::max(0, n - 1);
    }

    constexpr coefficients range(index_type first, index_type last) const {
        auto len = last - first;
        if(last > (index_type)raw_size() || first < 0) throw std::out_of_range("designated range out of range");
        coefficients result;
        std::copy_n(std::next(coefs_.begin(), first), len, result.coefs_.begin());
        result.find_degree(len);
        return result;
    }

    constexpr void clear() noexcept {
        degree_ = 0;
        std::fill(coefs_.begin(), coefs_.end(), zero);
    }

    constexpr void finalize() {
        find_degree(degree_);
    }

    friend constexpr bool operator==(const coefficients<T, U>& lhs, const coefficients<T, U>& rhs) {
        return lhs.coefs_ == rhs.coefs_;
    }
    friend constexpr bool operator!=(const coefficients<T, U>& lhs, const coefficients<T, U>& rhs) {
        return !(lhs == rhs);
    }
private:
    constexpr void find_degree(index_type start_index) noexcept {
        for(index_type i = start_index; i >= 0; --i) {
            if(coefs_.at(i) != zero) {
                degree_ = i;
                break;
            }
        }
    }
    inline static const value_type zero = value_type{};
    container_type coefs_;
    index_type degree_;
};


template<class T, detail::derived_expression U>
class coefficients<T, U> {
public:

    using value_type = T;
    using index_type = U;
    using container_type = std::map<index_type, value_type>;
    static_assert(U::sign_value == chao::sign::mp_signed);

    coefficients() = default;
    coefficients(const coefficients&) = default;
    coefficients(coefficients&&) = default;
    coefficients& operator=(const coefficients&) = default;
    coefficients& operator=(coefficients&&) = default;
    ~coefficients() = default;

    template<class ...Args>
    explicit coefficients(std::in_place_t, Args&& ...args)
        : coefs_(std::forward<Args>(args)...)
    {}

    size_t raw_size() const noexcept {
        return coefs_.size();
    }
    index_type size() const noexcept {
        return degree() + 1;
    }
    index_type degree() const noexcept {
        if (coefs_.size() > 0) return coefs_.rbegin()->first;
        return 0;
    }

    const value_type& front() const {
        return coefs_.begin()->second;
    }
    const value_type& back() const {
        return (--(coefs_.end()))->second;
    }

    const std::pair<index_type, value_type>& next_term(const index_type& i = index_type(-1)) const {
        using std::to_string;
        auto itr = coefs_.upper_bound(i);
        if (itr == coefs_.end()) throw std::out_of_range("no term larger than degree of" + to_string(degree()));
        return *itr;
    }
    index_type next_index(const index_type& i = index_type(-1)) const {
        using std::to_string;
        auto itr = coefs_.upper_bound(i);
        if (itr == coefs_.end()) return size();
        return itr->first;
    }

    const value_type& operator[](const index_type& i) const {
        if (coefs_.contains(i)) return coefs_.at(i);
        return zero;
    }

    const value_type& assign_at(index_type i, const value_type& v) {
        if(v == value_type{}) return zero;
        return coefs_[i] = v;
    }
    const value_type& add_to(index_type i, const value_type& v) {
        if (!coefs_.contains(i) && v == value_type{}) return zero;
        if ((coefs_[i] += v) == value_type{}) {
            coefs_.erase(i);
            return zero;
        }
        return coefs_[i];
    }

    void resize(const index_type& n, const value_type& v = value_type{}) {
        if (size() > n && v != value_type{}) {
            for (index_type i = size(); i < n; ++i) {
                coefs_[i] = v;
            }
        } else {
            coefs_.erase(coefs_.upper_bound(n), coefs_.end());
        }
    }

    coefficients range(const index_type& first, const index_type& last) const {
        coefficients res;
        auto end = coefs_.lower_bound(last);
        for(auto itr = coefs_.lower_bound(first); itr != end; ++itr) {
            res.assign_at(itr->first - first, itr->second);
        }
        return res;
    }

    void clear() noexcept {
        coefs_.clear();
    }

    void finalize() noexcept {return;}

    friend bool operator==(const coefficients<T, U>& lhs, const coefficients<T, U>& rhs) {
        return lhs.coefs_ == rhs.coefs_;
    }
    friend bool operator!=(const coefficients<T, U>& lhs, const coefficients<T, U>& rhs) {
        return !(lhs == rhs);
    }
private:
    inline static const value_type zero = value_type{};
    container_type coefs_;
};

template<class T, std::signed_integral U>
class coefficients<T, U> {
public:
    using value_type = T;
    using index_type = U;
    using container_type = std::vector<value_type>;

    coefficients()
        : coefs_(1, zero)
    {}
    coefficients(const coefficients&) = default;
    coefficients(coefficients&&) = default;
    coefficients& operator=(const coefficients&) = default;
    coefficients& operator=(coefficients&&) = default;
    ~coefficients() = default;

    template<class ...Args>
    explicit coefficients(std::in_place_t, Args&& ...args)
        : coefs_(std::forward<Args>(args)...)
    {}

    size_t raw_size() const noexcept {
        return coefs_.size();
    }
    index_type size() const noexcept {
        return raw_size();
    }
    index_type degree() const noexcept {
        return size() - 1;
    }

    const value_type& front() const {
        return coefs_.front();
    }
    const value_type& back() const {
        return coefs_.back();
    }

    std::pair<index_type, value_type> next_term(index_type i = index_type(-1)) const noexcept {
        using std::to_string;
        ++i;
        while(i < degree() && coefs_[i] == zero) ++i;
        return {i, coefs_.at(i)};
    }
    index_type next_index(index_type i = index_type(-1)) const {
        ++i;
        while(i < size() && coefs_.at(i) == zero) ++i;
        return i;
    }

    const value_type& operator[](const index_type& i) const noexcept {
        if (i < size()) return coefs_[i];
        return zero;
    }

    const value_type& assign_at(index_type i, const value_type& v) {
        return coefs_.at(i) = v;
    }
    const value_type& add_to(index_type i, const value_type& v) {
        return coefs_.at(i) += v;
    }

    void resize(index_type n, const value_type& v = value_type{}) {
        coefs_.resize(n, v);
    }

    coefficients range(index_type first, index_type last) const {
        if (first < 0 || last > size()) throw std::out_of_range("designated range out of range");
        return coefficients(std::in_place, coefs_.begin() + first, coefs_.begin() + last);
    }

    void clear() noexcept {
        coefs_.clear();
        coefs_.push_back(zero);
    }

    void finalize() {
        while (coefs_.back() == zero && coefs_.size() > 1) {
            coefs_.pop_back();
        }
    }

    friend bool operator==(const coefficients<T, U>& lhs, const coefficients<T, U>& rhs) {
        return lhs.coefs_ == rhs.coefs_;
    }
    friend bool operator!=(const coefficients<T, U>& lhs, const coefficients<T, U>& rhs) {
        return !(lhs == rhs);
    }
private:
    inline static const value_type zero = value_type{};
    container_type coefs_;
};

} // namespace chao
