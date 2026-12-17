#pragma once
#include <cstddef>
#include <cstdint>
#include <limits>
#include <tuple>
#include <vector>

using Value = std::int64_t;
using Axis = std::vector<Value>;

// The callers have already checked that both axes are nonempty and sorted.
inline bool pair_sums_fit_int64(const Axis& x, const Axis& y) {
    const __int128 smallest = static_cast<__int128>(x.front()) + y.front();
    const __int128 largest = static_cast<__int128>(x.back()) + y.back();
    return smallest >= std::numeric_limits<Value>::min() &&
           largest <= std::numeric_limits<Value>::max();
}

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
Output sort_all(const Axis& x, const Axis& y);
std::size_t validate(const Output& answer, const Axis& x, const Axis& y);
