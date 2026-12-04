#pragma once
#include <cstddef>
#include <cstdint>
#include <tuple>
#include <vector>

using Value = std::int64_t;
using Axis = std::vector<Value>;

struct Item {
    Value sum;
    int row, col;
    bool operator<(const Item& other) const {
        return std::tie(sum, row, col) < std::tie(other.sum, other.row, other.col);
    }
    bool operator==(const Item& other) const {
        return std::tie(sum, row, col) == std::tie(other.sum, other.row, other.col);
    }
};
using Output = std::vector<Item>;

Output row_tree(const Axis& x, const Axis& y);
Output replace_root_heap(const Axis& x, const Axis& y);
std::size_t validate(const Output& answer, const Axis& x, const Axis& y);
