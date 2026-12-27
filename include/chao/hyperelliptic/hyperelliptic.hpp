#pragma once

#include <cassert>
#include <compare>
#include <concepts>
#include <iterator>

#include "../finite_field.hpp"
#include "../mp_int.hpp"
#include "../polynomial.hpp"

namespace chao {

template<detail::ff_expr T, class L = int>
class hyperelliptic {
public:

    class property {
    public:
        using field_type = typename T::field_type;
        friend class hyperelliptic<T, L>;
        property() = delete;
        template<class M>
        explicit property(const polynomial<field_type, M>& f)
            : defining_equation{f}
        {}
        template<class M>
        explicit property(polynomial<field_type, M>&& f)
            : defining_equation{std::move(f)}
        {}
        polynomial<field_type, L> defining_equation;
    public:
        property(const property&) = default;
        [[nodiscard]]
        const polynomial<field_type, L>& f() const noexcept {
            return defining_equation;
        }
        [[nodiscard]]
        int genus() const {
            return (defining_equation.degree() - 1) / 2;
        }
        friend bool operator==(const property& p1, const property& p2) {
            return p1.defining_equation == p2.defining_equation;
        }
        friend bool operator!=(const property& p1, const property& p2) {
            return !(p1 == p2);
        }
    };

    struct point;

    struct divisor {
        using field_type = typename T::field_type;
        using length_designater = L;
        divisor() = default;
        explicit divisor(const property* p);
        explicit divisor(const property* p, group::id_type);
        explicit divisor(const property* p, group::zero_type);
        template<class M>
        divisor(const property* p, const polynomial<field_type, M>& u, const polynomial<field_type, M>& v);
        template<class M>
        divisor(const property* p, polynomial<field_type, M>&& u, polynomial<field_type, M>&& v);

        void reduce();
        divisor& operator+=(const divisor& d);
        divisor& operator-=(const divisor& d);
        template<detail::expression I>
        divisor& operator*=(const I& m) {
            using std::abs;
            decltype(auto) expv = abs(m);
            auto d = std::move(*this);
            *this = divisor::identity(d.prop_);
            while (expv) {
                if (expr_to_entity(expv & 1))
                    *this += d;
                d += d;
                expv >>= 1;
            }
            return m > 0 ? *this : *this = std::move(-*this);
        }
        template <std::output_iterator<point> OutputItr>
        void points(OutputItr&& out) const {
            std::string res;
            bool ret = points(res, std::forward<OutputItr>(out));
            if (!ret) throw std::runtime_error(res);
        }
        template <std::output_iterator<point> OutputItr>
        [[nodiscard]]
        bool points(std::string& error, OutputItr&& out) const {
            // factorize u
            std::list<std::pair<polynomial<field_type, L>, int>> factors = factorize(u);
            polynomial<field_type, L> r(field_type::identity());
            // for each factor f, find a root r of f and let y be v(x).
            // then (x, y) is a point of the divisor.
            if (!is_proper()) {
                error = "cannot convert to points.";
                return false;
            }
            for (const auto &[f, m] : factors) {
                if (f.degree() != 1) {
                    error = "not a linear factor.";
                    return false;
                }
                // find a root of f(x) = f[1]x + f[0]
                field_type x = f[0] / -f[1];
                if (prop_->defining_equation(x) != v(x) * v(x)) x = -x;
                int n = m;
                while(n--) {
                    *out++ = point(get_property(), x, v(x));
                }
                assert(prop_->f()(x) == v(x) * v(x));
            }
            return true;
        }
        [[nodiscard]]
        bool is_proper() const noexcept;
        [[nodiscard]]
        divisor operator-() const;

        [[nodiscard]]
        const property* get_property() const noexcept {
            return prop_;
        }

        [[nodiscard]]
        static divisor identity(const property* p);

        [[nodiscard]]
        friend divisor operator+(const divisor& d1, const divisor& d2) {
            divisor nd = d1;
            return nd += d2;
        }
        [[nodiscard]]
        friend divisor operator-(const divisor& d1, const divisor& d2) {
            return d1 + (-d2);
        }

        template<detail::expression I>
        [[nodiscard]]
        friend divisor operator*(const I& m, divisor d) {
            return d *= m;
        }
        template<detail::expression I>
        [[nodiscard]]
        friend divisor operator*(const divisor& d, const I& m) {
            return m * d;
        }

        [[nodiscard]]
        friend bool operator==(const divisor& d1, const divisor& d2) {
            assert(d1.prop_ == d2.prop_);
            return *d1.prop_ == *d2.prop_ && d1.u == d2.u && d1.v == d2.v;
        }

        [[nodiscard]]
        friend bool operator!=(const divisor& d1, const divisor& d2) {
            return !(d1 == d2);
        }

    private:
        const property* prop_;
    public:
        polynomial<field_type, length_designater> u, v;
    };

    struct point {
        using field_type = typename T::field_type;
        using length_designater = L;
        explicit point(const property* p);
        point(const property* p, const T& x, const T& y, const T& z = 1);
        point(const point&) = default;
        point(point&&) = default;
        point& operator=(const point&) = default;
        point& operator=(point&&) = default;

        [[nodiscard]]
        explicit operator divisor() const;
        [[nodiscard]]
        divisor get_divisor() const;
        [[nodiscard]]
        point operator-() const;
        [[nodiscard]]
        friend divisor operator+(const point& p1, const point& p2) {
            return (divisor)p1 + (divisor)p2;
        }

        [[nodiscard]]
        friend divisor operator-(const point& p1, const point& p2) {
            return (divisor)p1 + (divisor)-p2;
        }
        [[nodiscard]]
        friend bool operator==(const point& p1, const point& p2) {
            if (p1.z == 0 || p2.z == 0) return p1.z == p2.z;
            return *(p1.prop_) == *(p2.prop_) && p1.x/ p1.z == p2.x/p2.z && p1.y/p1.z == p2.y/p2.z;
        }
        [[nodiscard]]
        friend bool operator!=(const point& p1, const point& p2) {
            return !(p1 == p2);
        }
    private:
        const property* prop_;
    public:
        field_type x, y, z;
    };

    using field_type = typename T::field_type;

    hyperelliptic() = default;
    hyperelliptic(const hyperelliptic&) = delete;
    hyperelliptic(hyperelliptic&&) = default;

    hyperelliptic& operator=(const hyperelliptic&) & = default;
    hyperelliptic& operator=(hyperelliptic&&) & = default;

    explicit hyperelliptic(const polynomial<field_type>& f)
        : prop_{new property{f}}
    {
        if (f.degree() < 3) throw std::runtime_error("degree of defining equation must be at least 3");
    }
    explicit hyperelliptic(polynomial<field_type>&& f)
        : prop_{new property{std::move(f)}}
    {
        if (f.degree() < 3) throw std::runtime_error("degree of defining equation must be at least 3");
    }
    explicit hyperelliptic(const std::shared_ptr<property>& p)
        : prop_{p}
    {}

    [[nodiscard]]
    point get_point(const field_type& x, const field_type& y, const field_type& z = 1) const {
        return point(prop_.get(), x, y, z);
    }
    [[nodiscard]]
    bool on_curve(const field_type& x, const field_type& y) const noexcept {
        return prop_->f()(x) == y * y;
    }
    template<class M>
    [[nodiscard]]
    divisor get_divisor(const polynomial<field_type, M>& u, const polynomial<field_type, M>& v) const {
        return divisor(prop_.get(), u, v);
    }
    [[nodiscard]]
    divisor identity() const {
        return divisor(prop_.get(), group::id);
    }
    [[nodiscard]]
    const property* get_property() const noexcept {
        return prop_.get();
    }
private:
    std::unique_ptr<property> prop_;
};

/**
 * @brief Compute the order of divisor class group (Jacobian) of the hyperelliptic curve
 * @tparam I type of return value
 * @tparam T base field
 * @param h valid hyperelliptic curve
 * @return order of divisor class group
 * @note This function is not implemented yet.
 * @details Algorithm is based on the paper: P.Gaudry. Counting points on hyperelliptic curves over finite fields
 * This uses square root algorithm.
 * Its time complexity is O(sqrt(w)(log q)^2) where q is order of base field, w = 2*floor(4(q+1)*sqrt(q))
 */
template <detail::expression I, detail::ff_expr T, class L>
[[noreturn]][[maybe_unused]] 
inline I order([[maybe_unused]] const hyperelliptic<T, L>& h) {
    // using field_type = typename T::field_type;
    // P.Gaudry. Counting points on hyperelliptic curves over finite fields
    // Square root algorithm 
    throw "unimplemented";
}

} // namespace chao
