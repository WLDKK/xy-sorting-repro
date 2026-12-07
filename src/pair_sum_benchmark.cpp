// Time full tagged output on one sorted pair of integer arrays.
// Input: n, X[0..n-1], Y[0..n-1]. Output times are in nanoseconds.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <limits>
#include <queue>
#include <stdexcept>
#include <tuple>
#include <vector>

#include "tagged_output.hpp"

struct Record { Value sum; int first, last; };
using Block = std::vector<Record>;
Block merge_blocks(const Block& a, const Block& b, std::vector<int>& next) {
    Block result;
    result.reserve(a.size() + b.size());
    std::size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) {
        if (a[i].sum < b[j].sum) {
            result.push_back(a[i++]);
        } else if (b[j].sum < a[i].sum) {
            result.push_back(b[j++]);
        } else {
            next[a[i].last] = b[j].first;
            result.push_back({a[i].sum, a[i].first, b[j].last});
            ++i;
            ++j;
        }
    }
    result.insert(result.end(), a.begin()+i, a.end());
    result.insert(result.end(), b.begin()+j, b.end());
    return result;
}

Output row_tree(const Axis& x, const Axis& y) {
    const int n = static_cast<int>(x.size());
    std::vector<int> next(n*n, -1);
    std::vector<Block> blocks(n);
    for (int i = 0; i < n; ++i) {
        Block& row = blocks[i];
        row.reserve(n);
        for (int j = 0; j < n; ++j) {
            int cell = i*n+j;
            Value sum = x[i]+y[j];
            if (!row.empty() && row.back().sum == sum) {
                next[row.back().last] = cell;
                row.back().last = cell;
            } else {
                row.push_back({sum, cell, cell});
            }
        }
    }
    while (blocks.size() > 1) {
        std::vector<Block> parents;
        parents.reserve((blocks.size()+1)/2);
        for (std::size_t i = 0; i < blocks.size(); i += 2) {
            if (i+1 == blocks.size()) parents.push_back(std::move(blocks[i]));
            else parents.push_back(merge_blocks(blocks[i], blocks[i+1], next));
        }
        blocks.swap(parents);
    }
    Output result;
    result.reserve(n*n);
    for (const auto& record : blocks.front())
        for (int cell = record.first; cell >= 0; cell = next[cell])
            result.push_back({record.sum, cell/n, cell%n});
    return result;
}



#include <array>
#include <iterator>
#include <string>

// Bernstein, Section 3: replace the minimum by the next entry of that stream.
// Compare full triples to implement the manuscript's tie rule.
Output replace_root_heap(const Axis& x, const Axis& y) {
    const int n = static_cast<int>(x.size());
    Output heap, answer;
    heap.reserve(n);
    answer.reserve(static_cast<std::size_t>(n) * n);
    for (int i = 0; i < n; ++i) heap.push_back({x[i] + y[0], i, 0});
    std::make_heap(heap.begin(), heap.end(), [](const Item& a, const Item& b) { return b < a; });
    while (!heap.empty()) {
        Item next = heap.front();
        answer.push_back(next);
        if (++next.col < n) {
            next.sum = x[next.row] + y[next.col];
        } else {
            next = heap.back();
            heap.pop_back();
            if (heap.empty()) break;
        }
        std::size_t hole = 0;
        while (2*hole + 1 < heap.size()) {
            std::size_t child = 2*hole + 1;
            if (child+1 < heap.size() && heap[child+1] < heap[child]) ++child;
            if (!(heap[child] < next)) break;
            heap[hole] = heap[child];
            hole = child;
        }
        heap[hole] = next;
    }
    return answer;
}

Output sort_all(const Axis& x, const Axis& y) {
    Output answer;
    const int n = static_cast<int>(x.size());
    answer.reserve(static_cast<std::size_t>(n) * n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) answer.push_back({x[i] + y[j], i, j});
    std::sort(answer.begin(), answer.end());
    return answer;
}

std::size_t validate(const Output& answer, const Axis& x, const Axis& y) {
    const int n = static_cast<int>(x.size());
    if (answer.size() != x.size()*y.size()) throw std::runtime_error("Wrong output length");
    std::size_t groups = 0;
    for (std::size_t k = 0; k < answer.size(); ++k) {
        const auto& v = answer[k];
        if (v.row < 0 || v.col < 0 || v.row >= n || v.col >= n ||
            v.sum != x[v.row]+y[v.col]) throw std::runtime_error("Invalid triple");
        if (k && !(answer[k-1] < v)) throw std::runtime_error("Unsorted or repeated triple");
        if (!k || answer[k-1].sum != v.sum) ++groups;
    }
    return groups;
}

using Method = Output (*)(const Axis&, const Axis&);
using Times = std::vector<std::int64_t>;

// Count distinct records in each block by merging sorted sets, outside timed runs.
void report_levels(const Axis& x, const Axis& y) {
    std::vector<Axis> blocks;
    for (Value a : x) {
        Axis row;
        for (Value b : y) {
            Value sum = a+b;
            if (row.empty() || row.back()!=sum) row.push_back(sum);
        }
        blocks.push_back(std::move(row));
    }
    std::vector<std::size_t> records;
    std::size_t reads=0;
    while (true) {
        std::size_t total=0;
        for (const Axis& block : blocks) total += block.size();
        records.push_back(total);
        if (blocks.size()==1) break;
        std::vector<Axis> parents;
        for (std::size_t i=0; i<blocks.size(); i+=2) {
            if (i+1==blocks.size()) {
                parents.push_back(std::move(blocks[i]));
                continue;
            }
            const Axis& left=blocks[i];
            const Axis& right=blocks[i+1];
            reads += left.size()+right.size();
            Axis parent;
            parent.reserve(left.size()+right.size());
            std::set_union(left.begin(),left.end(),right.begin(),right.end(),std::back_inserter(parent));
            parents.push_back(std::move(parent));
        }
        blocks.swap(parents);
    }
    std::cout << "{\"S\":" << records.back() << ",\"reads\":" << reads << ",\"levels\":[";
    for (std::size_t i=0; i<records.size(); ++i) {
        if (i) std::cout << ',';
        std::cout << records[i];
    }
    std::cout << "]}\n";
}

#ifndef PAIR_SUM_NO_MAIN
#include "integer_baselines.hpp"

int main(int argc, char** argv) {
    int n;
    if (!(std::cin >> n) || n <= 0 || n > std::numeric_limits<int>::max()/n) return 1;
    Axis x(n), y(n);
    for (auto axis : {&x, &y}) {
        for (auto& v : *axis) if (!(std::cin >> v)) return 1;
        if (!std::is_sorted(axis->begin(), axis->end())) return 1;
    }
    if (!pair_sums_fit_int64(x, y)) {
        std::cerr << "pair sum outside int64\n";
        return 1;
    }
    if (argc==2 && std::string(argv[1])=="--levels") {
        report_levels(x,y);
        return 0;
    }
    if (argc == 2 && (std::string(argv[1]) == "--integer" ||
                      std::string(argv[1]) == "--integer-dense")) {
        try {
            integer_bench::compare(x, y, std::string(argv[1]) == "--integer-dense");
        } catch (const std::exception& e) {
            std::cerr << e.what() << '\n';
            return 1;
        }
        return 0;
    }
    if (argc!=1) return 1;
    std::array<Method, 3> methods{row_tree, replace_root_heap, sort_all};
    std::array<const char*,3> names{"tree", "root_heap", "sort_all"};
    std::size_t s = 0;
    for (auto method : methods) {
        auto current = validate(method(x,y), x, y);
        if (s && current != s) throw std::runtime_error("Warm-up support mismatch");
        s = current;
    }
    std::array<Times, 3> times;
    for (int block = 0; block < 2; ++block) {
        std::array<int,3> order{0,1,2};
        do {
            for (int m : order) {
                auto start = std::chrono::steady_clock::now();
                auto answer = methods[m](x,y);
                auto end = std::chrono::steady_clock::now();
                if (validate(answer,x,y) != s) throw std::runtime_error("Support mismatch");
                times[m].push_back(std::chrono::duration_cast<std::chrono::nanoseconds>(end-start).count());
            }
        } while (std::next_permutation(order.begin(),order.end()));
    }
    std::cout << "{\"checked\":" << x.size()*y.size() << ",\"S\":" << s;
    for (int m = 0; m < 3; ++m) {
        std::cout << ",\"" << names[m] << "_ns\":[";
        for (std::size_t i = 0; i < times[m].size(); ++i) {
            if (i) std::cout << ',';
            std::cout << times[m][i];
        }
        std::cout << ']';
    }
    std::cout << "}\n";
}
#endif
