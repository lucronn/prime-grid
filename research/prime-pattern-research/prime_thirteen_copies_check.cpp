// Independent replay. A row fails if some prime divisor forbids a yes.
// Quadratic character masks repeat every 120120. Check every potentially
// necessary prime up to the square root, with the larger one forced by Jacobi.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

#ifdef NDEBUG
#error Retain the checks
#endif

using Number = std::uint64_t;
constexpr int D = 30030;
constexpr int period = 4*D;
constexpr int span = 12*D;
constexpr int grid = 536838145;
constexpr Number high = 100000000000000ULL;
constexpr int limit = 10000000;
using RowMask = std::uint16_t;

struct Prime {
    int p;
    int negative_inverse;
    RowMask bad;

    RowMask rejected(Number start) const {
        int i = (start % p) * negative_inverse % p;
        return i < 13 ? (bad & (1 << i)) : 0;
    }
};

int inverse(int a, int p) {
    Number result = 1;
    Number x = a % p;
    for (int n = p-2; n; n >>= 1) {
        if (n & 1) result = result * x % p;
        x = x * x % p;
    }
    assert(result*a % p == 1);
    return int(result);
}

std::vector<Prime> divisors() {
    std::array<RowMask, period> bad{};
    for (int i = 1; i < period; i += 2)
        if (std::gcd(i, D) == 1) std::cin >> bad[i];
    assert(std::cin);
    std::vector<Prime> primes;
    std::vector<bool> crossed(limit+1);
    for (int p = 2; p <= limit; ++p) {
        if (crossed[p]) continue;
        if (p <= limit/p)
            for (int n = p*p; n <= limit; n += p) crossed[n] = true;
        if (p > 13) primes.push_back({p, p-inverse(D,p), bad[p%period]});
    }
    assert(primes.size() == 664579-6);
    return primes;
}

void near_misses(const std::vector<int>& residues, const std::vector<Prime>& primes) {
    int count = 0;
    for (int r : residues) {
        for (Number a = r; a+span <= grid; a += period) {
            ++count;
            RowMask bad = 0;
            for (const auto &test : primes) {
                if (Number(test.p)*test.p > a+span) break;
                bad |= test.rejected(a);
                if (bad & (bad-1)) break;
            }
            if (!(bad & (bad-1))) std::cout << "near " << a << " " << bad << '\n';
        }
    }
    assert(count == 803912);
}

// Enumerate acceptable starts modulo a wheel independent of the Jacobi period.
// Combine them with each starting class via CRT.
constexpr int wheel = 17*19*23*29;
constexpr Number stride = Number(period)*wheel;
constexpr int cut = 2039;
constexpr int words = int(high / stride / 64 + 1);

std::vector<Number> translations(const std::vector<Prime>& primes) {
    std::vector<Number> offsets;
    for (int i = 0; i < wheel; ++i) {
        Number a = Number(i) * period;
        if (std::none_of(primes.begin(), primes.begin()+4,
                         [a](const Prime &q) { return q.rejected(a); }))
            offsets.push_back(a);
    }
    assert(offsets.size() == 3840);
    return offsets;
}

struct Screen {
    int p;
    int inv;
    std::vector<Number> bits;

    Screen(const Prime& test) : p(test.p), inv(inverse(stride % p, p)),
                                bits((p+64*words+63)/64, ~Number(0)) {
        // Index this bit string by a / stride modulo p. For each forbidden
        // row, clear all of its translations through the end of the string.
        for (int i = 0; i < 13; ++i) {
            if (!(test.bad & (1 << i))) continue;
            int first = (p - Number(i)*D*inv%p) % p;
            for (int j = first; j < int(bits.size())*64; j += p)
                bits[j/64] &= ~(Number(1) << (j%64));
        }
        bits.push_back(0);
    }

    Number section(int j) const {
        Number first = bits[j/64] >> (j%64);
        return j%64 ? first | bits[j/64+1] << (64-j%64) : first;
    }
};

void all_matches(const std::vector<int>& residues, const std::vector<Prime>& primes) {
    auto offsets = translations(primes);
    auto tail = primes.begin()+4;
    std::vector<Screen> screens;
    while (tail->p <= cut) screens.emplace_back(*tail++);
    Number after_wheel = 0, after_cut = 0;
    int multiplier = 1;
    while (Number(multiplier)*wheel % period != 1) ++multiplier;
    for (int r : residues) {
        // Pick a multiple of wheel congruent to r mod period.
        Number base = Number(r) * multiplier % period * wheel;
        for (Number offset : offsets) {
            Number a = (base + offset) % stride;
            assert(a % period == Number(r) && a > 0);
            int last = (high-span-a)/stride;
            after_wheel += last+1;
            std::array<Number, words> flags;
            std::array<int, words> active;
            int left = last/64+1;
            std::fill_n(flags.begin(), left, ~Number(0));
            flags[left-1] >>= 63-last%64;
            std::iota(active.begin(), active.begin()+left, 0);

            for (const auto &test : screens) {
                int shift = (a % test.p)*test.inv % test.p;
                int kept = 0;
                for (int i = 0; i < left; ++i) {
                    int w = active[i];
                    flags[w] &= test.section(shift+64*w);
                    if (flags[w]) active[kept++] = w;
                }
                left = kept;
                if (!left) break;
            }

            for (int i = 0; i < left; ++i) {
                int w = active[i];
                for (Number v = flags[w]; v; v &= v-1) {
                    Number start = a + stride * (64*w + __builtin_ctzll(v));
                    assert(start + span <= high);
                    ++after_cut;
                    bool rejected = false;
                    for (auto q = tail; q != primes.end() && Number(q->p)*q->p <= start+span; ++q) {
                        if (q->rejected(start)) {
                            rejected = true;
                            break;
                        }
                    }
                    if (!rejected) std::cout << "match " << start << '\n';
                }
            }
        }
    }
    std::cout << "counts " << after_wheel << ' ' << after_cut << '\n';
}

int main() {
    std::vector<int> residues(180);
    for (auto &a : residues) std::cin >> a;
    auto primes = divisors();
    near_misses(residues, primes);
    all_matches(residues, primes);
}
