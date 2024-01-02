#pragma once

#include "../../finite_field.hpp"
#include "../../../Eigen/Core"

namespace chao::detail {

struct calc {
    template<class T>
    [[nodiscard]]
    static Eigen::MatrixX<T> gauss_elimination(Eigen::MatrixX<T> m) {
        int processed_row = 0;
        for (int i = 0; i < m.rows(); ++i) {
            // find row with non-zero i-th element
            int p = processed_row;
            while (p < m.rows() && m(p, i) == 0) ++p;
            if (p == m.rows()) continue;
            /**
             * @post m(p, i) != 0 && m(r, i) == 0 for all r < p
             */
            // swap row
            if (p != processed_row) m.row(processed_row).swap(m.row(p));
            /**
             * @post m(processed_row, i) != 0
             */
            m.row(processed_row) *= m(processed_row, i).inv();
            // eliminate j-th row except for processed_row-th row
            for (int j = 0; j < m.rows(); ++j) {
                if (m(j, i) == 0 || j == processed_row) continue;
                m.row(j) -= m(j, i) * m.row(processed_row);
            }
            ++processed_row;
        }
        return m;
    }

    template<class T, class ...Args>
    [[nodiscard]]
    static Eigen::MatrixX<T> kernel(const Eigen::MatrixX<T>& m, Args&&...zero_initializers) {
        Eigen::MatrixX<T> basis;
        auto eliminated = gauss_elimination(m);
        int processed_column = 0;
        if (eliminated.rows() < eliminated.cols()) {
            T zero(std::forward<Args>(zero_initializers)...);
            int r = eliminated.rows();
            eliminated.conservativeResize(eliminated.cols(), eliminated.cols());
            for (int i = r; i < eliminated.rows(); ++i) {
                for (int j = 0; j < eliminated.cols(); ++j) {
                    eliminated(i, j) = zero;
                }
            }
        } else eliminated.conservativeResize(eliminated.cols(), eliminated.cols());
        for(int r = 0; r < eliminated.rows(); ++r) {
            int k;
            // find non-zero row
            for (k = r; k < eliminated.cols(); ++k) {
                if (eliminated(r, k) != 0) break;
            }
            // assert(eliminated(r, k) == T::identity());
            for (int c = processed_column; 0 <= c && c < k && c < eliminated.cols(); ++c) {
                basis.conservativeResize(eliminated.cols(), basis.cols() + 1);
                basis.col(basis.cols() - 1) = -eliminated.col(c);
                basis(c, basis.cols() - 1) = T::identity();
            }
            processed_column = k + 1;
            if (k == eliminated.rows()) break;
        }
        return basis;
    }

};

}
