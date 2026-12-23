// Pair sieve. Each bit marks a distinct translate of both columns.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

using U = std::uint64_t;
constexpr int step = 30030;
constexpr int cut = 719;
constexpr int wheel[] = {2, 3, 5, 7, 17, 19, 23, 29};

struct Mask {
    int p;
    std::vector<U> bits;
};

bool prime(int p) {
    for (int d = 2; d * d <= p; ++d)
        if (p % d == 0) return false;
    return p >= 2;
}

std::vector<int> allowed(int p, int height, int gap) {
    std::vector<int> accept(p, 1);
    for (int i = 0; i < height; ++i)
        for (int x : {0, gap})
            accept[(p - (step * i + x) % p) % p] = 0;
    return accept;
}

int main(int argc, char** argv) {
    assert(argc == 5);
    const int height = std::atoi(argv[1]);
    const int gap = std::atoi(argv[2]);
    const U low = std::strtoull(argv[3], nullptr, 10);
    const U high = std::strtoull(argv[4], nullptr, 10);
    assert(height >= 7 && height <= 15);
    assert(gap >= 2 && gap <= 12 && gap % 2 == 0);
    assert(cut < low && low <= high && high <= 1000000000000ULL);

    U period = 1;
    std::vector<U> residues{0};
    for (int p : wheel) {
        auto accept = allowed(p, height, gap);
        std::vector<U> next;
        for (int j = 0; j < p; ++j) {
            for (U r : residues) {
                U n = r + period * j;
                if (accept[n % p]) next.push_back(n);
            }
        }
        residues.swap(next);
        period *= p;
    }
    assert(std::is_sorted(residues.begin(), residues.end()));
    std::vector<Mask> masks;
    for (int p = 2; p <= cut; ++p) {
        if (period % p == 0 || !prime(p)) continue;
        auto accept = allowed(p, height, gap);
        Mask m{p, std::vector<U>(p)};
        for (int j = 0; j < 64; ++j)
            for (int r = 0; r < p; ++r)
                m.bits[r] |= U(accept[(r + period * j) % p]) << j;
        masks.push_back(std::move(m));
    }
    // A single lookup covers both remaining prime divisors of the step.
    assert(masks[0].p == 11 && masks[1].p == 13);
    Mask both{143, std::vector<U>(143)};
    for (int r = 0; r < 143; ++r)
        both.bits[r] = masks[0].bits[r % 11] & masks[1].bits[r % 13];

    for (U base = low / period * period; base <= high; base += 64 * period) {
        for (U r : residues) {
            U start = base + r;
            if (start > high) break;
            U bits = both.bits[start % 143];
            if (start < low) bits &= ~U(1);
            if (start + 63 * period > high)
                bits &= ~U(0) >> (63 - (high - start) / period);
            for (std::size_t i = 2; bits && i < masks.size(); ++i) {
                const auto& m = masks[i];
                bits &= m.bits[start % m.p];
            }
            while (bits) {
                U n = start + period * __builtin_ctzll(bits);
                if (std::fwrite(&n, sizeof(n), 1, stdout) != 1) return 1;
                bits &= bits - 1;
            }
        }
    }
    return std::fflush(stdout) == 0 ? 0 : 1;
}
