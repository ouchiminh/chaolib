#pragma once
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <ranges>

#include "../../finite_field.hpp"
#include "../../../Eigen/Core"

namespace chao::detail {

struct calc {
private:
    template<class T>
    [[nodiscard]]
    static Eigen::MatrixX<T>& gauss_elimination_impl(Eigen::MatrixX<T>& m) {
        std::size_t processed_row = 0;
        // for (int i = 0; i < m.rows(); ++i) {
        //     // find row with non-zero i-th element
        //     int p = processed_row;
        //     while (p < m.rows() && m(p, i) == 0) ++p;
        //     if (p == m.rows()) continue;
        //     /**
        //      * @post m(p, i) != 0 && m(r, i) == 0 for all r < p
        //      */
        //     // swap row
        //     if (p != processed_row) m.row(processed_row).swap(m.row(p));
        //     /**
        //      * @post m(processed_row, i) != 0
        //      */
        //     m.row(processed_row) *= m(processed_row, i).inv();
        //     // eliminate j-th row except for processed_row-th row
        //     for (int j = 0; j < m.rows(); ++j) {
        //         if (m(j, i) == 0 || j == processed_row) continue;
        //         m.row(j) -= m(j, i) * m.row(processed_row);
        //     }
        //     ++processed_row;
        // }
        // return m;
        for(long long j = 0; j < m.cols(); ++j) {
            for(long long i = processed_row; i < m.rows(); ++i) {
                if (m(i, j) != 0) {
                    m.row(i) *= m(i, j).inv();
                    for(long long k = 0; k < m.rows(); ++k) {
                        if (k == i || m(k, j) == 0) continue;
                        m.row(k) -= m(k, j) * m.row(i);
                    }
                    m.row(i).swap(m.row(processed_row++));
                    break;
                }
            }
        }
        return m;
    }
public:
    template<class T>
    [[nodiscard]]
    static Eigen::MatrixX<T>& gauss_elimination(Eigen::MatrixX<T>&& m) {
        return gauss_elimination_impl(m);
    }
    template<class T>
    [[nodiscard]]
    static Eigen::MatrixX<T> gauss_elimination(const Eigen::MatrixX<T>& m) {
        Eigen::MatrixX<T> copy = m;
        return gauss_elimination_impl(copy);
    }

    template<class T, class ...Args>
    [[nodiscard]]
    static Eigen::MatrixX<T> reduced_to_basis(Eigen::MatrixX<T>&& reduced, Args&&...zero_initializers) {
        Eigen::MatrixX<T> basis;
        // https://marksmath.org/classes/Fall2019LinearAlgebra/demos/null_space_basis.html
        std::vector<long long> D, F;
        for (long long i = 0; i < reduced.rows(); ++i) {
            long long leading = D.size() ? D.back() : 0;
            for(long long j = leading; j < reduced.cols(); ++j) {
                if (reduced(i, j) == 1) {
                    D.push_back(j);
                    break;
                }
            }
        }
        auto iota = std::ranges::views::iota(0LL, reduced.cols());
        std::set_difference(
            iota.begin(), iota.end(),
            D.begin(), D.end(),
            std::back_inserter(F)
        );
        auto z = [&](long long i, long long j) -> T {
            bool is_i_in_F = std::find(F.begin(), F.end(), i) != F.end();
            T zero{std::forward<Args>(zero_initializers)...};
            if (is_i_in_F && i == F[j]) return (zero = 1);
            else if (is_i_in_F && i != F[j]) return zero;
            else {
                auto k = std::distance(D.begin(), std::find(D.begin(), D.end(), i));
                assert(k < reduced.rows() && F[j] < reduced.cols());
                return -reduced(k, F[j]);
            }
        };
        for(std::size_t j = 0; j < F.size(); ++j){
            basis.conservativeResize(reduced.cols(), basis.cols() + 1);
            for(long long i = 0; i < reduced.cols(); ++i) {
                basis(i, j) = z(i, j);
            }
        }
        return basis;
    }

    template<class T, class ...Args>
    [[nodiscard]]
    static Eigen::MatrixX<T> kernel(const Eigen::MatrixX<T>& m, Args&&...zero_initializers) {
        Eigen::MatrixX<T> basis;
        return reduced_to_basis(gauss_elimination(m), std::forward<Args>(zero_initializers)...);
    }

};

}
