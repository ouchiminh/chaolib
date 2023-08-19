#pragma once

#include "../../finite_field.hpp"
#include "../../../Eigen/Core"

namespace chao::detail {

struct calc {

    template<ff_expr T>
    [[nodiscard]]
    static Eigen::MatrixX<T> kernel(Eigen::MatrixX<T> m) {
        Eigen::MatrixX<T> basis;
        // gauss elimination
        for (int i = 0; i < m.rows(); ++i) {
            // find row with non-zero i-th element
            int p = i;
            while (p < m.rows() && m(p, i) == 0) ++p;
            if (p == m.rows()) {
                // i-th column is zero at all rows
                // add basis vector
                basis.conservativeResize(m.rows(), basis.cols() + 1);
                for (int j = 0; j < m.rows(); ++j) {
                    basis(j, basis.cols() - 1) = -m(j, i);
                }
                basis(i, basis.cols() - 1) = T(1);
            }

            if (p >= m.rows()) continue;
            if (p != i) m.row(i).swap(m.row(p));
            // eliminate above i-th row
            T inv = m(i, i).inv();
            for (int j = 0; j < i; ++j) {
                if (m(j, i) == 0) continue;
                T c = m(j, i) * inv;
                m.row(j) -= c * m.row(i);
            }
            // eliminate i-th row
            m.row(i) *= inv;
            // eliminate under i-th row
            for (int j = i + 1; j < m.rows(); ++j) {
                if (m(j, i) == 0) continue;
                T c = m(j, i) * inv;
                m.row(j) -= c * m.row(i);
            }
        }
        return basis;
    } 

};

}
