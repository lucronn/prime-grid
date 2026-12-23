// Independent Phi_10(B^(2^20)) check. Run in the lab directory with C++17 -O3.
// Supply the little-endian survivor mask as the sole argument to compare it.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <iterator>
#include <vector>

using U = std::uint64_t;
using W = __uint128_t;
using Id = std::uint32_t;
constexpr int n = 120;
constexpr U stride = 10ull << 20;
constexpr U limit = 1ull << 44;
constexpr Id choose2(Id k) { return k*(k-1)/2; }
constexpr Id choose3(Id k) { return choose2(k)*(k-2)/3; }
constexpr Id choose4(Id k) { return choose3(k)*(k-3)/4; }
constexpr Id total = choose4(n);
static_assert(total == 8214570);
using Axis = std::array<U, n>;

Axis bases() {
    Axis out{};
    int count = 0;
    for (U a = 912988; count < n; a += 2) {
        if (a % 11 != 3 && a % 11 != 8) continue;
        U odd = a >> __builtin_ctzll(a);
        if (odd < 5) continue;
        U p = 3;
        while (p*p <= odd && odd % p) p += 2;
        if (p*p > odd) out[count++] = a;
    }
    assert(out.back() < (1u << 20));
    return out;
}

U inverse(U x, U modulus) {
    std::int64_t a = modulus, b = x, c = 0, d = 1;
    while (b) {
        std::int64_t quotient = a/b;
        std::int64_t next = a-quotient*b, coefficient = c-quotient*d;
        a = b;
        b = next;
        c = d;
        d = coefficient;
    }
    assert(a == 1);
    return c < 0 ? c+modulus : c;
}

std::vector<U> trial_primes() {
    // q=1+stride*t always exceeds sqrt(limit). Every possible smaller
    // prime divisor has a unique forbidden t, except the divisors 2 and 5.
    constexpr Id bound = 1u << 22;
    std::vector<unsigned char> prime(bound, 1), eligible((limit-2)/stride+1, 1);
    for (U p = 3; p < bound; p += 2) {
        if (!prime[p]) continue;
        for (U j = p*p; j < bound; j += 2*p) prime[j] = 0;
        if (p == 5) continue;
        U t = p-inverse(stride % p, p);
        for (; t < eligible.size(); t += p) eligible[t] = 0;
    }
    std::vector<U> values;
    for (U t = 1; t < eligible.size(); ++t) {
        if (eligible[t]) values.push_back(1+stride*t);
    }
    return values;
}

struct Arithmetic {
    U q;
    double reciprocal;
    explicit Arithmetic(U prime) : q(prime), reciprocal((1.0-0x1p-50)/prime) {}
    // All operands are below 2^44, hence exact as doubles. The 2^-50 bias
    // exceeds rounding error from the division and two products. The real
    // quotient is underestimated by less than 1/32. The exact remainder
    // before correction is in [0,2q), so its low 64 bits suffice.
    U mul(U a, U b) const {
        U quotient = U(double(a)*double(b)*reciprocal);
        U r = a*b-quotient*q;
        return r >= q ? r-q : r;
    }
};

struct PairInfo {
    Id contribution;
    int i, l;
};

struct Sieve {
    Axis axes = bases();
    std::vector<unsigned char> alive = std::vector<unsigned char>((total+7)/8, 255);
    U matches = 0, hits = 0;
    static constexpr int entries = (n-2)*(n-3)/2;
    static constexpr U index_mask = 0xffff;
    static constexpr int slots = 1 << 13;
    std::array<PairInfo, entries+1> outer{};
    std::array<std::uint16_t, entries+1> next{};
    std::array<U, slots> table{};

    Sieve() {
        alive.back() >>= (8-total%8)%8;
        int id = 0;
        for (int i = 0; i < n-3; ++i) {
            for (int l = n-1; l >= i+3; --l) {
                outer[++id] = {choose4(l)+Id(i), i, l};
            }
        }
        assert(id == entries);
    }

    void polynomial(const PairInfo& pair, int j, int k, const Arithmetic& mod) {
        ++matches;
        U q = mod.q;
        // Reconstruct B independently of the join. No factor-class test here.
        W b = W(axes[pair.i])*axes[j]*axes[k]*axes[pair.l];
        U x = b % q;
        for (int bit = 0; bit < 20; ++bit) x = mod.mul(x, x);
        // Phi_10(x) = (x-1)x(x^2+1)+1, using exact integer remainders.
        U square = W(x)*x % q;
        U difference = (square+q-x) % q;
        if ((W(difference)*(square+1)+1) % q != 0) return;
        ++hits;
        Id rank = pair.contribution + choose2(j) + choose3(k);
        alive[rank/8] &= ~(1u << (rank % 8));
    }

    // Each bucket contains a linked-list head and a small occupancy mask.
    // A missing fingerprint skips the list. Equal keys are always checked.
    static U hash(U x) { return x*0xd6e8feb86659fd93ull; }
    static U slot(U h) { return h >> 51; }
    static U mark(U h) { return (U(1) << 16) << ((h >> 40) & 31); }

    void trial(U q) {
        Arithmetic mod(q);
        Axis forward, reverse;
        U prefix = 1;
        for (int i = 0; i < n; ++i) {
            U x = axes[i];
            for (int bit = 0; bit < 20; ++bit) x = mod.mul(x, x);
            U square = mod.mul(x, x);
            forward[i] = mod.mul(mod.mul(square, square), x);
            reverse[i] = prefix;
            prefix = mod.mul(prefix, forward[i]);
        }
        U reciprocal = inverse(prefix, q);
        for (int i = n-1; i >= 0; --i) {
            reverse[i] = mod.mul(reverse[i], reciprocal);
            reciprocal = mod.mul(reciprocal, forward[i]);
        }
        assert(reciprocal == 1);
        table.fill(0);
        int id = 0;
        for (int j = 1; j < n-2; ++j) {
            // Insert (j-1,k+1) before querying (j,k). Descending k ensures
            // all (i,l) with i<j<k<l have already been inserted exactly once.
            for (int k = n-2; k > j; --k) {
                U out = hash(mod.mul(forward[j-1], forward[k+1]));
                U& bucket = table[slot(out)];
                next[++id] = bucket & index_mask;
                bucket = (bucket & ~index_mask) | mark(out) | id;
                U target = q-mod.mul(reverse[j], reverse[k]);
                U in = hash(target);
                U head = table[slot(in)];
                if (!(head & mark(in))) continue;
                for (int h = head & index_mask; h; h = next[h]) {
                    const PairInfo& pair = outer[h];
                    if (pair.l > k && mod.mul(forward[pair.i], forward[pair.l]) == target) {
                        polynomial(pair, j, k, mod);
                    }
                }
            }
        }
        assert(id == entries);
    }

    void check_rows(const std::vector<unsigned char>& early) const {
        assert(early.size() == alive.size());
        U total_early = 0, rows = 0, picked = 0, passed = 0;
        double expected = 0;
        for (Id j = 1; j < n-2; ++j) {
            U all = 0, final = 0, chosen = 0;
            for (Id k = j+1; k < n-1; ++k) {
                for (Id l = k+1; l < n; ++l) {
                    const Id start = choose2(j)+choose3(k)+choose4(l);
                    Id before = 0, after = 0;
                    for (Id r = start; r < start+j; ++r) {
                        before += (early[r/8] >> (r%8)) & 1;
                        after += (alive[r/8] >> (r%8)) & 1;
                    }
                    all += before;
                    final += after;
                    if (j >= 16 && 4*before >= 3*j) {
                        ++rows;
                        chosen += before;
                        passed += after;
                    }
                }
            }
            total_early += all;
            picked += chosen;
            if (chosen) expected += double(chosen)*final/all;
        }
        std::printf("40-bit survivors %llu dense rows %llu picked %llu passed %llu expected %.6f\n",
                    total_early, rows, picked, passed, expected);
    }

    void report(const char* filename) const {
        U count = 0, sum = 0;
        Id first = total, last = 0;
        for (Id r = 0; r < total; ++r) {
            if (alive[r/8] & (1u << (r%8))) {
                if (count++ == 0) first = r;
                last = r;
                sum += r;
            }
        }
        std::printf("matches %llu strikes %llu survivors %llu sum %llu first %u last %u\n",
                    matches, hits, count, sum, first, last);
        if (filename) {
            std::ifstream source(filename, std::ios::binary);
            assert(source);
            std::vector<unsigned char> reference(std::istreambuf_iterator<char>(source), {});
            assert(reference == alive);
            std::printf("All %zu bytes agree with %s\n", alive.size(), filename);
        }
    }
};

int main(int argc, char** argv) {
    static_assert(sizeof(double) == 8);
    assert(argc <= 2);
    std::clock_t started = std::clock();
    Sieve sieve;
    auto primes = trial_primes();
    std::printf("bases %llu ... %llu, primes %zu (%llu ... %llu)\n",
                sieve.axes.front(), sieve.axes.back(), primes.size(), primes.front(), primes.back());
    std::fflush(stdout);
    std::vector<unsigned char> early;
    for (U q : primes) {
        if (early.empty() && q > (1ull << 40)) early = sieve.alive;
        sieve.trial(q);
    }
    sieve.check_rows(early);
    sieve.report(argc == 2 ? argv[1] : nullptr);
    std::printf("CPU seconds %.3f\n", double(std::clock()-started)/CLOCKS_PER_SEC);
}
