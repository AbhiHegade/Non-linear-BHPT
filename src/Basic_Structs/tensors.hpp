#ifndef BASIC_STRUCTS_TENSORS_HPP
#define BASIC_STRUCTS_TENSORS_HPP

#include <array>

struct Vec2 {
    std::array<double, 2> data{};
};

struct Vec4 {
    std::array<double, 4> data{};
};

struct tens22 {
    std::array<std::array<double, 2>, 2> data{};
};

struct tens44 {
    std::array<std::array<double, 4>, 4> data{};
};

struct tens222 {
    std::array<std::array<std::array<double, 2>, 2>, 2> data{};
};

struct tens444 {
    std::array<std::array<std::array<double, 4>, 4>, 4> data{};
};

struct tens2222 {
    std::array<std::array<std::array<std::array<double, 2>, 2>, 2>, 2> data{};
};

struct tens4444 {
    std::array<std::array<std::array<std::array<double, 4>, 4>, 4>, 4> data{};
};

#endif
