#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

#include "tagged_output.hpp"

namespace integer_bench {

// Signed sums are checked before timing. Unsigned subtraction gives the exact
// nonnegative distance from the minimum, even across the int64 sign boundary.
inline std::uint64_t distance_from(Value value, Value minimum) {
    return static_cast<std::uint64_t>(value) - static_cast<std::uint64_t>(minimum);
}

template<class Visit>
void enumerate(const Axis& x, const Axis& y, Visit visit) {
    const int n = static_cast<int>(x.size());
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            visit(Item{x[i] + y[j], i, j});
}

template<class Bins>
void prefix_offsets(Bins& bins) {
    std::size_t next = 0;
    for (auto& count : bins) {
        const std::size_t width = count;
        count = next;
        next += width;
    }
}

inline Output counting(const Axis& x, const Axis& y) {
    const Value low = x.front() + y.front();
    const auto span = distance_from(x.back() + y.back(), low);
    if (span >= 4 * static_cast<std::uint64_t>(x.size()))
        throw std::invalid_argument("dense control requires a sum range of at most 4n values");
    std::vector<std::size_t> offsets(static_cast<std::size_t>(span) + 1);
    enumerate(x, y, [&](Item item) { ++offsets[distance_from(item.sum, low)]; });
    prefix_offsets(offsets);
    Output answer(x.size() * y.size());
    enumerate(x, y, [&](Item item) { answer[offsets[distance_from(item.sum, low)]++] = item; });
    return answer;
}

inline Output radix(const Axis& x, const Axis& y) {
    const Value low = x.front() + y.front();
    const auto span = distance_from(x.back() + y.back(), low);
    const std::size_t size = x.size() * y.size();
    if (span == 0) {
        Output answer;
        answer.reserve(size);
        enumerate(x, y, [&](Item item) { answer.push_back(item); });
        return answer;
    }
    // Highest relevant byte is determined from the endpoints. Compute all byte
    // histograms in one traversal, then scatter the first byte in row-major order.
    unsigned digits = 0;
    for (auto rest = span; rest; rest >>= 8) ++digits;
    using Histogram = std::array<std::size_t, 256>;
    std::vector<Histogram> offsets(digits, Histogram{});
    enumerate(x, y, [&](Item item) {
        auto key = distance_from(item.sum, low);
        for (auto& bins : offsets) {
            ++bins[key & 255u];
            key >>= 8;
        }
    });
    for (auto& bins : offsets) prefix_offsets(bins);

    Output answer(size);
    enumerate(x, y, [&](Item item) {
        const auto digit = distance_from(item.sum, low) & 255u;
        answer[offsets[0][digit]++] = item;
    });
    if (digits > 1) {
        Output scratch(size);
        for (unsigned pass = 1; pass < digits; ++pass) {
            auto& bins = offsets[pass];
            const unsigned shift = 8 * pass;
            for (const Item& item : answer) {
                const auto digit = (distance_from(item.sum, low) >> shift) & 255u;
                scratch[bins[digit]++] = item;
            }
            answer.swap(scratch);
        }
    }
    return answer;
}

struct Algorithm {
    const char* name;
    Output (*run)(const Axis&, const Axis&);
};

// Rotating this row balances positions and first-order carryover for even
// method counts. For odd counts include the reversed square as well.
inline std::vector<std::vector<int>> balanced_orders(int m) {
    std::vector<int> first{0};
    for (int j = 1; j < m; ++j)
        first.push_back(j % 2 ? (j+1)/2 : m-j/2);
    std::vector<std::vector<int>> orders;
    for (int shift = 0; shift < m; ++shift) {
        auto row = first;
        for (int& index : row) index = (index + shift) % m;
        orders.push_back(row);
        if (m % 2) {
            std::reverse(row.begin(), row.end());
            orders.push_back(row);
        }
    }
    return orders;
}

inline void compare(const Axis& x, const Axis& y, bool dense) {
    std::vector<Algorithm> methods{{"tree", row_tree}, {"root_heap", replace_root_heap},
                                   {"sort_all", sort_all}, {"radix", radix}};
    if (dense) methods.push_back({"counting", counting});
    std::size_t support = 0;
    for (const auto& method : methods) {
        const auto groups = validate(method.run(x, y), x, y);
        if (support && support != groups) throw std::runtime_error("warm-up support mismatch");
        support = groups;
    }
    const auto orders = balanced_orders(static_cast<int>(methods.size()));
    std::cout << "{\"checked\":" << x.size()*y.size() << ",\"S\":" << support << ",\"runs\":[";
    for (int round = 0; round < 20; ++round) {
        const auto& order = orders[round % orders.size()];
        if (round) std::cout << ',';
        std::cout << '[';
        bool first = true;
        for (int index : order) {
            using Clock = std::chrono::steady_clock;
            const auto start = Clock::now();
            auto output = methods[index].run(x, y);
            const auto end = Clock::now();
            if (validate(output, x, y) != support) throw std::runtime_error("timed support mismatch");
            const auto ns = std::chrono::duration_cast<std::chrono::nanoseconds>(end-start).count();
            if (!first) std::cout << ',';
            std::cout << "[\"" << methods[index].name << "\"," << ns << ']';
            first = false;
        }
        std::cout << ']';
    }
    std::cout << "]}\n";
}

} // namespace integer_bench
