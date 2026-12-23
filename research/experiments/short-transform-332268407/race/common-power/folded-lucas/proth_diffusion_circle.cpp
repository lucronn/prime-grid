// Traverse all norm-one tags once. Read the packed 28-bit trial mask on stdin.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>

using u32 = std::uint32_t;
using u64 = std::uint64_t;

constexpr u32 length = (1u << 27) + 1;
constexpr u32 prime = 2 * length + 1;
constexpr u32 zero = prime - 89213809;
constexpr u64 polynomial = 0x651a0b5d682c53ULL;

static u64 next_tag(u64 tag) {
    u64 shifted = tag << 1;
    return shifted ^ ((shifted >> 54) * polynomial);
}

int main() {
    std::vector<unsigned char> mask(1u << 25);
    if (!std::cin.read(reinterpret_cast<char*>(mask.data()), mask.size())) return 1;
    // gamma^(L/3) rotates a tag by a primitive cube root of unity.
    // Record the three blocks together so the number of surviving orbits is exact.
    u32 residue = 1;
    u64 tag = 1;
    u64 word = 0;
    u64 full = 0;
    u64 index_sum = 0;
    std::vector<unsigned char> occupancy(length / 3);
    for (u32 j = 0; j < length; ++j) {
        const u32 i = zero - residue;
        const u32 live = (mask[i / 8] >> (i % 8)) & 1;
        occupancy[j % (length / 3)] += live;
        index_sum += i * live;
        word ^= live * tag;
        full ^= tag;
        residue = std::min(2 * residue, prime - 2 * residue);
        tag = next_tag(tag);
    }
    if (residue != 1 || tag != 1 || full != 0) return 2;
    u32 histogram[4] = {};
    for (auto count : occupancy) ++histogram[count];
    std::cout << word << " " << index_sum;
    for (auto count : histogram) std::cout << " " << count;
    std::cout << "\n";
}
