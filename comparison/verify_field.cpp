#include <array>
#include <iostream>
#include <limits>
#include <random>

#include "legacy-src/kernel_field.hpp"
#define field optimized_field
#include "../src/kernel_field.hpp"
#undef field

int main() {
    using field::Wide;
    using field::Word;
    const Wide max = std::numeric_limits<Wide>::max();
    const std::array<Word, 10> moduli{
        1, 2, 3, 131, 65537, 134217689, Word(1) << 31,
        (Word(1) << 31) + 11, 4294967291u, std::numeric_limits<Word>::max()
    };
    std::mt19937_64 rng(20261206);
    std::size_t reductions = 0;
    for (Word p : moduli) {
        const optimized_field::UnsignedRemainder reduce(p);
        const Wide near_max_multiple = (max / p) * p;
        const auto check = [&](Wide x) {
            ++reductions;
            if (reduce(x) == x % p) return true;
            std::cerr << "Remainder mismatch for modulus " << p << " and value " << x << '\n';
            return false;
        };
        for (Wide x : {Wide(0), Wide(1), Wide(p) - 1, Wide(p), Wide(p) + 1,
                       Wide(p) * p, near_max_multiple - 1, near_max_multiple,
                       max - 1, max}) {
            if (!check(x)) return 1;
        }
        for (int i = 0; i < 24000; ++i) {
            if (!check(rng())) return 1;
        }
    }

    std::size_t kernels = 0;
    for (Word p : {2u, 131u, 65537u, 134217689u}) {
        for (int dim : {4, 8, 17, 32}) {
            const int half = dim / 2;
            for (int count : {0, 1, 4 * dim, 1200}) {
                field::Rows rows;
                for (int i = 0; i < count; ++i) {
                    rows.push_back({int(rng() % half), half + int(rng() % (dim - half)),
                                    int(rng() % half), half + int(rng() % (dim - half))});
                }
                for (Word seed : {0u, 55u, 1729u, 20261128u}) {
                    field::Bits old_bits(seed);
                    optimized_field::Bits new_bits(seed);
                    field::Counts old_counts;
                    optimized_field::Counts new_counts;
                    const auto old_vector = field::kernel(rows, dim, p, old_bits, old_counts);
                    const auto new_vector = optimized_field::kernel(rows, dim, p, new_bits, new_counts);
                    if (old_vector != new_vector || old_counts.products != new_counts.products ||
                        old_counts.rows_visited != new_counts.rows_visited) {
                        std::cerr << "Kernel mismatch for p=" << p << ", dim=" << dim
                                  << ", rows=" << count << ", seed=" << seed << '\n';
                        return 1;
                    }
                    for (int i = 0; i < 8; ++i) {
                        if (old_bits.bits(32) != new_bits.bits(32)) {
                            std::cerr << "Different random stream after the kernel call\n";
                            return 1;
                        }
                    }
                    ++kernels;
                }
            }
        }
    }
    std::cout << reductions << " exact remainders, " << kernels
              << " identical kernel vectors and random streams\n";
}
