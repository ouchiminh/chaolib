#pragma once
#include <type_traits>
#include "../finite_field.hpp"

namespace chao {

template<auto A, auto B>
class elliptic_curve {
public:
    using field_type = std::remove_cvref_t<decltype(A)>;
    struct point_t {
        field_type x, y, z;
    };


};

}