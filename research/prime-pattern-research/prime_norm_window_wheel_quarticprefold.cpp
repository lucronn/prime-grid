// Paired native carry replay. Coefficient generation and checks are outside timing.
#include "prime_norm_window_wheel_quarticcarry.hpp"

#include <algorithm>
#include <cassert>
#include <ctime>
#include <iostream>
#include <random>
#include <string>

using namespace quartic_carry;
using Digits = std::vector<std::int64_t>;
using Bytes = std::vector<std::uint8_t>;
constexpr Word p = 18446744069335941119ULL, q = 18446743888170319871ULL;

struct Residues {
    std::vector<Word> first, second;

    explicit Residues(std::size_t size) : first(size), second(size) {}

    void put(std::size_t i, Signed x) {
        auto residue = [x](Word prime) {
            Signed r = x % Signed(prime);
            return Word(r < 0 ? r+prime : r);
        };
        first[i] = residue(p);
        second[i] = residue(q);
    }
};

void exact_cases() {
    int n, a, t, v, scale, top;
    while (std::cin >> n >> a >> t >> v >> scale >> top) {
        Digits data(4*n), baseline, trial;
        for (auto& d : data) std::cin >> d;
        Residues old(4*n), folded(4*n);
        for (auto* pair : {&old, &folded}) {
            for (int i = 0; i < 4*n; ++i) {
                std::int64_t value;
                std::cin >> value;
                pair->put(i, value);
            }
        }
        assert(std::cin);
        int high = finish_square(data, top, old.first, old.second, p, q, a, t, v, scale, baseline);
        absorb_top(data, top, t, v);
        int raw = finish_square(data, 0, folded.first, folded.second, p, q, a, t, v, scale, trial);
        assert(raw == high && trial == baseline);
        if (!(n & 1)) {
            Bytes bytes;
            pack_diagonals(data, bytes);
            int packed = finish_square(data, 0, folded.first, folded.second, p, q, a, t, v,
                                       scale, trial, &bytes);
            assert(packed == high && trial == baseline);
        }
        std::cout << high;
        for (auto d : baseline) std::cout << ' ' << d;
        std::cout << '\n';
    }
}

// Generate four correction terms by reducing the degree-six polynomial.
std::array<Signed, 4> adjustment(const Digits& data, int i, int n, int t, int v, int top) {
    std::array<Signed, 7> c{};
    for (int k = 0; k < 4; ++k) c[k+2] = Signed(2*top)*data[i+k*n];
    if (!i) c[6] = top*top;
    for (int j = 6; j >= 4; --j) {
        c[j-1] -= t*c[j];
        c[j-2] -= v*c[j];
        c[j-4] -= c[j];
    }
    return {c[0], c[1], c[2], c[3]};
}

void compare(int v, int t, int top, std::mt19937_64& rng) {
    constexpr int n = 3 << 15;
    const int a = 52*n+5*n/8+(t > 0);
    const int scale = top == 0 ? 1 : (top > 0 ? 3 : 6);
    Digits data(4*n), baseline(4*n), trial(4*n);
    Bytes bytes(n/2);
    Residues old(4*n), folded(4*n);
    Schedule schedule(n, a);
    for (int j = 0; j < 4*n; ++j) {
        Word radix = Word(1) << schedule.next();
        data[j] = std::int64_t(rng()%(2*radix-1))-std::int64_t(radix-1);
    }
    const auto original = std::array{data[0], data[2*n], data[3*n]};
    unsigned e = 0;
    for (int i = 0; i < n; ++i) {
        auto parity = parities(data, i, n, e, a, v);
        auto change = adjustment(data, i, n, t, v, top);
        for (int k = 0; k < 4; ++k) {
            // Use the entire parity lift, including magnitudes above 2^127.
            // Leave enough room for the signed adjustment below the CRT limit.
            constexpr Wide limit = Wide(p)*q-(Wide(1) << 66);
            Wide magnitude;
            do {
                Word upper = rng();
                magnitude = (Wide(upper) << 64) + rng();
            } while (magnitude >= limit);
            magnitude ^= (Word(magnitude)^parity[k]) & 1;
            bool negative = rng() & 1;
            auto residue = [&](Word prime) {
                Word r = magnitude % prime;
                return negative && r ? prime-r : r;
            };
            auto j = i+k*n;
            old.first[j] = residue(p);
            old.second[j] = residue(q);
            auto adjust = [&](Word r, Word prime) {
                Signed z = (Signed(r)+change[k]) % Signed(prime);
                return Word(z < 0 ? z+prime : z);
            };
            folded.first[j] = adjust(old.first[j], p);
            folded.second[j] = adjust(old.second[j], q);
        }
        e += schedule.next();
    }
    int high = finish_square(data, top, old.first, old.second, p, q, a, t, v, scale, baseline);
    // Three cyclic permutations and their reversals balance every position.
    for (int visit = 0; visit < 6; ++visit) {
        std::array<double, 3> seconds{};
        for (int place = 0; place < 3; ++place) {
            int arm = (visit+(visit < 3 ? place : 2-place))%3;
            auto& pair = arm ? folded : old;
            auto start = std::clock();
            if (arm) absorb_top(data, top, t, v);
            if (arm == 2) pack_diagonals(data, bytes);
            int result = finish_square(data, arm ? 0 : top, pair.first, pair.second, p, q, a, t, v,
                                       scale, trial, arm == 2 ? &bytes : nullptr);
            seconds[arm] = double(std::clock()-start)/CLOCKS_PER_SEC;
            assert(result == high && trial == baseline);
            data[0] = original[0];
            data[2*n] = original[1];
            data[3*n] = original[2];
        }
        std::cout << v << ' ' << t << ' ' << top << ' ' << visit;
        for (double s : seconds) std::cout << ' ' << s;
        std::cout << '\n';
    }
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--check") {
        exact_cases();
        return 0;
    }
    assert(argc == 1);
    std::mt19937_64 rng(20261221393ULL);
    for (int v : {-238, 239})
        for (int t : {-1, 1})
            for (int top : {0, 1, -1, 2, -2})
                compare(v, t, top, rng);
}
