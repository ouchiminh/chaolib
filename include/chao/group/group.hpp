#pragma once

namespace chao {

namespace group {

struct zero_type{};
struct one_type{};
struct id_type{};

inline constexpr zero_type zero{};
inline constexpr one_type one{};
inline constexpr id_type id{};
inline constexpr id_type identity{};

struct additive_tag {} additive;
struct multiplicative_tag {} multiplicative;

} // namespace group

}