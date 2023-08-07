#pragma once

#include <map>
#include <unordered_map>
#include <variant>
#include <vector>

namespace chao {

enum class data_structure {
    normal,
    dense = normal,
    sparse,
};

// 多項式の次数と項の和の比に応じてデータ構造を動的に切り替える画期的なクラス
template<class T, class U>
struct coefficients {
    constexpr static int deg_nomial_ratio_threashold = 4;
    using value_type = T;
    template<data_structure Type>
    using container_type = std::conditional_t<Type == data_structure::dense, std::vector<T>, std::map<U, T>>;
    using variant_type = std::variant<container_type<data_structure::dense>, container_type<data_structure::sparse>>;
    using index_type = U;

    std::variant<std::vector<T>, std::map<index_type, T>> coefs;
    data_structure current_type;

    coefficients()
        : coefs{std::in_place_index<0>, T{}}
        , current_type{data_structure::normal}
    {}

    coefficients(const coefficients &) = default;
    coefficients(coefficients &&) = default;

    coefficients(index_type deg, const T&)
        : coefs {
            deg < deg_nomial_ratio_threashold ?
                variant_type{std::in_place_index<0>, deg + 1, T{}} :
                variant_type{std::in_place_index<1>}
        }
        , current_type{deg < deg_nomial_ratio_threashold ? data_structure::dense : data_structure::sparse}
    {}
    coefficients(data_structure type)
        : coefs {
            type == data_structure::normal ?
                variant_type{std::in_place_index<0>, T{}} :
                variant_type{std::in_place_index<1>, T{}}
        }
        , current_type{type}
    {}
    coefficients(const container_type<data_structure::dense>& other)
        : coefs{std::in_place_index<0>, other}
        , type{data_structure::dense}
    {}
    coefficients(container_type<data_structure::dense>&& other)
        : coefs{std::in_place_index<0>, std::move(other)}
        , type{data_structure::dense}
    {}
    coefficients(const container_type<data_structure::sparse>& other)
        : coefs{std::in_place_index<1>, other}
        , type{data_structure::sparse}
    {}
    coefficients(container_type<data_structure::sparse>&& other)
        : coefs{std::in_place_index<1>, std::move(other)}
        , type{data_structure::sparse}
    {}

    value_type& operator[](index_type i) {
        return std::visit(
            [](auto& container) -> value_type& {
                return container[i];
            }, coefs
        );
    }
    const value_type& operator[](index_type i) const {
        struct visitor {
            const value_type& operator()(const std::vector<T>& v, index_type i) const noexcept {
                return v[i];
            }
            const value_type& operator()(const std::map<index_type, T>& m, index_type i) const noexcept {
                if (m.contains(i)) {
                    return m.at(i);
                } else {
                    return T{};
                }
            }
        };
        return std::visit(
            [](const auto& container) -> const value_type& {
                return container.at(i);
            }, coefs
        );
    }
    size_t size() const noexcept {
        return std::visit(
            [](const auto& container) -> size_t {
                return container.size();
            }, coefs
        );
    }
    size_t count_nomials() const noexcept {
        struct visitor {
            size_t operator()(const std::vector<T>& v) const noexcept {
                size_t count = 0;
                for(const auto& c : v) {
                    if(c != T{}) {
                        ++count;
                    }
                }
                return count;
            }
            size_t operator()(const std::map<size_t, T>& m) const noexcept {
                return m.size();
            }
        };
        return std::visit(visitor{}, coefs);
    }
    index_type degree() const noexcept {
        struct visitor {
            size_t operator()(const std::vector<T>& v) const noexcept {
                return v.size() - 1;
            }
            index_type operator()(const std::map<size_t, T>& m) const noexcept {
                return m.rbegin()->first;
            }
        };
        return std::visit(visitor{}, coefs);
    }

    value_type& back() {
        struct visitor {
            value_type& operator()(std::vector<T>& v) const noexcept {
                return v.back();
            }
            value_type& operator()(std::map<size_t, T>& m) const noexcept {
                return m.rbegin()->second;
            }
        };
        return std::visit(visitor{}, coefs);
    }
    const value_type& back() const {
        struct visitor {
            const value_type& operator()(std::vector<T>& v) const noexcept {
                return v.back();
            }
            const value_type& operator()(std::map<index_type, T>& m) const noexcept {
                return m.rbegin()->second;
            }
        };
        return std::visit(visitor{}, coefs);
    }
    void pop_back() {
        struct visitor {
            void operator()(std::vector<T>& v) const noexcept {
                v.pop_back();
            }
            void operator()(std::map<index_type, T>& m) const noexcept {
                m.erase(m.rbegin());
            }
        };
        return std::visit(visitor{}, coefs);
    }

    void resize(index_type sz) {
        struct visitor {
            void operator()(std::vector<T>& v, std::size_t sz, coefficients* c) const noexcept {
                // 次数 / 項の数が閾値以上ならば、データ構造を変更する
                v.resize(sz);
                if (c->degree() / c->count_nomials() >= deg_nomial_ratio_threashold) {
                    for(size_t i = 0; i < v.size(); ++i) {
                        if (v[i] != T{} || i == 0) {
                            c->coefs.emplace<1>(i, v[i]);
                        }
                    }
                }
            }
            void operator()(std::map<size_t, T>& m, std::size_t sz, coefficients*) const noexcept {
                if (m.size() > sz)
                    m.erase(std::next(m.begin(), sz), m.end());
            }
        };
        return std::visit(visitor{}, coefs, sz, this);
    }

};

} // namespace chao
