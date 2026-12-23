// All 13-row symmetric prime covers. Bit zero is the first row in both masks.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>

#ifdef NDEBUG
#error Run the census with assertions enabled.
#endif

namespace {
constexpr int top = 536838145;
constexpr int rows = 13;
constexpr int last_bit = top / 2;
using Word = std::uint64_t;
using Bits = std::vector<Word>;

bool bit(const Bits &bits, int index) {
    return bits[index / 64] >> (index % 64) & 1;
}

Word strip(const Bits &bits, int start) {
    const int shift = start % 64;
    const Word *data = bits.data() + start / 64;
    if (!shift) return data[0];
    return (data[0] >> shift) | (data[1] << (64 - shift));
}

struct Grid {
    // Index n/2 represents the odd integer n. One word of padding allows
    // the last partial strip on either side to be read without clipping.
    Bits forward = Bits(last_bit / 64 + 2, ~Word{0});
    Bits backward = Bits(forward.size(), 0);

    Grid() {
        forward[0] &= ~Word{1};
        for (int p = 3; p*p <= top; p += 2) {
            if (!bit(forward, p/2)) continue;
            for (int i = p*p/2; i <= last_bit; i += p)
                forward[i/64] &= ~(Word{1} << (i%64));
        }
        for (int word = 0; word <= last_bit / 64; ++word) {
            Word remaining = forward[word];
            while (remaining) {
                const int i = last_bit - (64*word + __builtin_ctzll(remaining));
                if (i < 0) break;
                backward[i/64] |= Word{1} << (i%64);
                remaining &= remaining - 1;
            }
        }
    }
};

void scan(const Grid &grid, int a, int step) {
    // An odd distance gives two even values above 2 on every row after
    // the first. Bit j in a strip represents an even distance 2*(base+j).
    const int limit = std::min(a-1, top-a-12*step) / 2;
    std::array<int, rows> index{};
    for (int i = 0; i < rows; ++i) {
        index[i] = (a+i*step)/2;
        assert(bit(grid.forward, index[i]) && bit(grid.backward, last_bit-index[i]));
    }
    for (int base = 1; base <= limit; base += 64) {
        Word alive = ~Word{0};
        for (int center : index) {
            alive &= strip(grid.forward, center+base)
                   | strip(grid.backward, last_bit-center+base);
            if (!alive) break;
        }
        while (alive) {
            const int offset = base + __builtin_ctzll(alive);
            if (offset > limit) break;
            alive &= alive-1;
            const int d = 2*offset;
            if ((d <= 12*step && d%step == 0) ||
                (2*d <= 12*step && 2*d%step == 0)) continue;
            int left = 0, right = 0;
            for (int i = 0; i < rows; ++i) {
                left  |= bit(grid.forward, index[i]-offset) << i;
                right |= bit(grid.forward, index[i]+offset) << i;
            }
            assert((left | right) == (1 << rows)-1);
            std::cout << a << ' ' << step << ' ' << d << ' ' << left << ' ' << right << '\n';
        }
    }
}
}  // namespace

int main() {
    std::ios_base::sync_with_stdio(false);
    const Grid grid;
    std::ifstream file("prime_thirteen.csv");
    std::string line;
    assert(std::getline(file, line) && line.find("length,first,step,last") == 0);
    int runs = 0, windows = 0;
    while (std::getline(file, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream fields(line);
        int length, a, step, last;
        assert(fields >> length >> a >> step >> last);
        assert(a > 2 && a%2 == 1 && step > 0 && step%30030 == 0);
        assert(length >= rows && last == a+(length-1)*step && last <= top);
        ++runs;
        for (int i = 0; i <= length-rows; ++i) {
            scan(grid, a+i*step, step);
            ++windows;
        }
    }
    assert(file.eof() && runs == 494 && windows == 596);
}
