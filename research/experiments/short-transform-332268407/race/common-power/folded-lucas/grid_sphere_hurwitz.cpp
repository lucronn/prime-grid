// Primitive-character Krylov samples for the signed ternary prime grid.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <vector>

namespace {
using Word = std::uint64_t;

// Work modulo X^(3n)-1. At readout X^(2n+j) becomes X^j + X^(n+j).
// Keeping all three thirds makes every multiplier a circular shift.
template<int N>
struct Polynomial {
    static constexpr int bits = 3*N;
    static constexpr int words = (bits + 63)/64;
    std::array<Word, words> data{};

    void add_shift(const Polynomial& src, int shift) {
        // View the rotation as a left and a right shift of a zero-padded vector.
        const int left = shift/64, lo = shift%64;
        for (int i=0; i<words-left; ++i) data[i+left] ^= src.data[i] << lo;
        if (lo)
            for (int i=0; i<words-left-1; ++i) data[i+left+1] ^= src.data[i] >> (64-lo);

        const int right = (bits-shift)/64, hi = (bits-shift)%64;
        for (int i=right; i<words; ++i) data[i-right] ^= src.data[i] >> hi;
        if (hi)
            for (int i=right+1; i<words; ++i) data[i-right-1] ^= src.data[i] << (64-hi);
    }
    void trim() {
        data.back() &= (Word(1) << (bits%64)) - 1;
    }
    Word read(int pos) const {
        return (data[pos/64] >> (pos%64)) & 1;
    }
};

template<int N>
void sample(const int* edges, std::uint8_t* result) {
    std::vector<Polynomial<N>> state(N), next(N);
    state[0].data[0] = 1;
    for (int step=0; step<4*N*N; ++step) {
        // Keep eight possible scalar probes from the first diagonal entry.
        std::uint8_t probes = 0;
        for (int offset=0; offset<std::min(8, 2*N); ++offset) {
            Word bit = state[0].read(offset) ^ state[0].read(2*N+offset%N);
            probes |= bit << offset;
        }
        result[step] = probes;
        std::fill(next.begin(), next.end(), Polynomial<N>{});
        for (int i=0; i<3*N; ++i) {
            const int* edge = edges+3*i;
            next[edge[1]].add_shift(state[edge[0]], edge[2]);
        }
        for (auto& v : next) v.trim();
        state.swap(next);
    }
}
}  // namespace

extern "C" void powers(int n, const int* edges, std::uint8_t* result) {
    for (int i=0; i<3*n; ++i) {
        assert(0 <= edges[3*i] && edges[3*i] < n);
        assert(0 <= edges[3*i+1] && edges[3*i+1] < n);
        assert(0 <= edges[3*i+2] && edges[3*i+2] < 3*n);
    }
    switch (n) {
        case 1: return sample<1>(edges, result);
        case 3: return sample<3>(edges, result);
        case 9: return sample<9>(edges, result);
        case 27: return sample<27>(edges, result);
        case 81: return sample<81>(edges, result);
        case 243: return sample<243>(edges, result);
        default: assert(false);
    }
}
