// Search aligned overlays in 64 consecutive starts along one 30,030 column.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <utility>
#include <vector>

using Bits = std::uint64_t;
using Cell = std::pair<int, int>;
constexpr int step = 30030;
constexpr int limit = 536838145;
constexpr int rows = limit/step+1;
constexpr int last = (limit-13)/(12*step);

struct Strike {
    int p;
    int inverse;
};

std::vector<Strike> small_primes() {
    std::vector<Strike> result;
    for (int p=17; p*p<=limit; p+=2) {
        if (std::gcd(p, step) != 1) continue;
        bool prime = true;
        for (const auto& s : result) {
            if (s.p*s.p > p) break;
            if (p%s.p == 0) {
                prime = false;
                break;
            }
        }
        if (!prime) continue;
        int inverse = 1;
        while ((inverse*step)%p != 1) ++inverse;
        result.push_back({p, inverse});
    }
    return result;
}

// Entry t is the word of prime flags from start+t*step through start+(t+63)*step.
void fill(std::vector<Bits>& column, int start, const std::vector<Strike>& strikes) {
    assert(std::gcd(start, step) == 1);
    std::vector<unsigned char> prime(rows, 1);
    if (start == 1) prime[0] = 0;
    for (auto [p, inv] : strikes) {
        int t = (p-start%p)*inv % p;
        if (start+t*step == p) t += p;
        for (; t<rows; t+=p) prime[t] = 0;
    }
    Bits word = 0;
    for (int t=rows-1; t>=0; --t) {
        word = (word << 1) | prime[t];
        column[t] = word;
    }
}

// In each lane, two more bits plus the previous parity produce one carry.
// The number of carries is exactly the number of hits divided by two, rounded down.
template<std::size_t N>
std::array<Bits, N/2> halve(const std::array<Bits, N>& words) {
    std::array<Bits, N/2> carries;
    Bits parity = N%2 ? words[0] : 0;
    for (std::size_t i=0; i<N/2; ++i) {
        Bits a = words[2*i+N%2], b = words[2*i+N%2+1];
        carries[i] = (a & b) | ((a ^ b) & parity);
        parity ^= a ^ b;
    }
    return carries;
}

template<std::size_t N>
Bits qualifying(const std::array<Bits, N>& words) {
    if constexpr (N == 22) {
        // The side-only test needs at least nine carries out of eleven.
        Bits zero = ~Bits(0), one = zero, two = zero;
        for (Bits carry : halve(words)) {
            two = (two & carry) | one;
            one = (one & carry) | zero;
            zero &= carry;
        }
        return two;
    } else {
        auto q = halve(halve(halve(words)));
        // At least three of the remaining bits give at least 24 matches.
        Bits high = q[0] & q[1] & q[2];
        if constexpr (N >= 32)
            high |= q[3] & ((q[0] & q[1]) | ((q[0] ^ q[1]) & q[2]));
        return high;
    }
}

template<int N>
void scan(int a, const std::vector<Cell>& cells, const std::array<std::vector<Bits>, 13>& columns) {
    assert(cells.size() == N);
    for (int k=1; k<=last; ++k) {
        int end = limit-12*k*step-12;
        if (a > end) break;
        std::array<const Bits*, N> input;
        for (int i=0; i<N; ++i) {
            auto [r,c] = cells[i];
            input[i] = columns[c].data()+r*k;
        }
        for (int t=0; t<=(end-a)/step; t+=64) {
            std::array<Bits, N> words;
            for (int i=0; i<N; ++i) words[i] = input[i][t];
            Bits high = qualifying(words);
            while (high) {
                int index = t+__builtin_ctzll(high);
                int start = a+index*step;
                if (start <= end && start > 13)
                    std::cout << start << ' ' << k << '\n';
                high &= high-1;
            }
        }
    }
}

int main() {
    std::vector<Cell> saved;
    int row, col;
    while (std::cin >> row >> col) saved.emplace_back(row, col);
    assert(saved.size() == 35 || saved.size() == 22);
    const std::size_t threshold = saved.size() == 35 ? 24 : 18;
    auto strikes = small_primes();
    std::array<std::vector<Bits>, 13> columns;
    for (auto& v : columns) v.resize(rows);
    std::int64_t visited = 0;
    for (int a=1; a<=step; ++a) {
        std::vector<Cell> cells;
        for (auto [r,c] : saved)
            if (std::gcd(a+c, step) == 1) cells.emplace_back(r, c);
        if (cells.size() < threshold) continue;
        for (int c=0; c<13; ++c)
            if (std::gcd(a+c, step) == 1) fill(columns[c], a+c, strikes);
        for (int k=1; k<=last; ++k) {
            int end = limit-12*k*step-12;
            if (end >= a) visited += 1+(end-a)/step-(a<=13);
        }
        switch (cells.size()) {
            case 22: scan<22>(a, cells, columns); break;
            case 25: scan<25>(a, cells, columns); break;
            case 28: scan<28>(a, cells, columns); break;
            case 30: scan<30>(a, cells, columns); break;
            case 35: scan<35>(a, cells, columns); break;
            default: assert(false);
        }
    }
    std::cerr << "Visits after the column bound " << visited << '\n';
}
