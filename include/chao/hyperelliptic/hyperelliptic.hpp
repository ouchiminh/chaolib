#pragma once

#include <memory>

#include "../finite_field.hpp"
#include "../mp_int.hpp"
#include "../polynomial.hpp"

namespace chao {

template<detail::ff_expr T>
class hyperelliptic {
public:
    using field_type = typename T::field_type;

    hyperelliptic() = default;
    hyperelliptic(const hyperelliptic&) = default;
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

    class property {
    public:
        using field_type = typename T::field_type;
    private:
        friend class hyperelliptic<T>;
        property() = delete;
        explicit property(const polynomial<field_type>& f)
            : defining_equation{f}
        {}
        explicit property(polynomial<field_type>&& f)
            : defining_equation{std::move(f)}
        {}
        polynomial<field_type> defining_equation;
    public:
        property(const property&) = default;
        [[nodiscard]]
        const polynomial<field_type>& f() const noexcept {
            return defining_equation;
        }
        [[nodiscard]]
        int genus() const {
            return (defining_equation.degree() - 1) / 2;
        }
    };
    struct divisor {
        using field_type = typename T::field_type;
        explicit divisor(const std::shared_ptr<property>& p);
        explicit divisor(group::id_type);
        explicit divisor(group::zero_type);
        divisor(const std::shared_ptr<property>& p, const polynomial<field_type>& u, const polynomial<field_type>& v);
        divisor(const std::shared_ptr<property>& p, polynomial<field_type>&& u, polynomial<field_type>&& v);

        void reduce();
        [[nodiscard]]
        divisor identity() const;

        [[nodiscard]]
        divisor operator-() const;
        [[nodiscard]]
        friend divisor operator+(const divisor& d1, const divisor& d2) {
            assert(d1.prop_ == d2.prop_);
            auto [d, s1, s2, s3] = ex_gcd(d1.u, d2.u, d1.v + d2.v);
            polynomial<field_type> u = d1.u * d2.u / (d^2);
            auto [l, t1, t2] = ex_gcd(d, u);
            polynomial<field_type> v = (t1*(s1*d1.u*d2.v + s2*d2.u*d1.v + s3 * (d1.v * d2.v + d1.prop_->f())))/l % u; 

            divisor r{d1.prop_, std::move(u), std::move(v)};
            r.reduce();
            return r;
        }
        [[nodiscard]]
        friend divisor operator-(const divisor& d1, const divisor& d2) {
            return d1 + (-d2);
        }

        std::shared_ptr<property> prop_;
        polynomial<field_type> u, v;
    };
    struct point {
        using field_type = typename T::field_type;
        explicit point(const std::shared_ptr<property>& p);
        point(const std::shared_ptr<property>& p, const T& x, const T& y, const T& z = 1);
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

        std::shared_ptr<property> prop_;
        field_type x, y, z;
    };

    [[nodiscard]]
    point get_point(const field_type& x, const field_type& y, const field_type& z = 1) const {
        return point(prop_, x, y, z);
    }
    [[nodiscard]]
    divisor get_divisor(const polynomial<field_type>& u, const polynomial<field_type>& v) const {
        return divisor(prop_, u, v);
    }
    [[nodiscard]]
    divisor identity() const {
        return divisor(prop_, polynomial<field_type>{1}, polynomial<field_type>{0});
    }
    [[nodiscard]]
    const property& get_property() const noexcept {
        return *prop_;
    }
private:
    std::shared_ptr<property> prop_;
};

template <detail::expression I, detail::ff_expr T>
inline I order(const hyperelliptic<T>& h) {
    using field_type = typename T::field_type;
    constexpr auto field_type
    // L進位数計算法
    // Handbook of Elliptic and Hyperelliptic Curve Cryptography 17.1.2
}

} // namespace chao
