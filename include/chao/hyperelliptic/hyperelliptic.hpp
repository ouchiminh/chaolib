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
        using field_type = typename T::field_type;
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
        const polynomial<field_type>& get_defining_equation() const noexcept {
            return defining_equation;
        }
    };
    struct divisor {
        using field_type = typename T::field_type;
        explicit divisor(const std::shared_ptr<property>& p);
        divisor(const std::shared_ptr<property>& p, const polynomial<field_type>& u, const polynomial<field_type>& v);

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

        operator divisor() const;

        std::shared_ptr<property> prop_;
        field_type x, y, z;

        friend hyperelliptic<T>::divisor operator+(const point& lhs, const point& rhs)
        {
            using field_type = typename T::field_type;
            assert(lhs.prop_ && lhs.prop_ == rhs.prop_);

            const chao::polynomial<field_type> x = polynomial<field_type>::variable();
            chao::polynomial<field_type> u = field_type::identity();
            chao::polynomial<field_type> v = field_type::identity();
            const chao::polynomial<field_type>& f = lhs.prop_->defining_equation;

            u = (x - lhs.x) * (x - rhs.x);
            auto factors = factorize(f % u);

            std::cerr << "u = " << u << "\n";

            return {lhs.prop_, u, v};
        }

    };

    point get_point(const field_type& x, const field_type& y, const field_type& z = 1) const {
        return {prop_, x, y, z};
    }
private:
    std::shared_ptr<property> prop_;
};

}
