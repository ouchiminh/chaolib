#pragma once

namespace chao {

struct group {

    struct zero_type{};
    struct id_type{};

    static constexpr zero_type zero{};
    static constexpr id_type id{};
    static constexpr id_type identity{};
};

}