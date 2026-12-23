// Reverse the label order and divide the candidate square by a square of two.
// Only odd moduli occur, so the divisions here are invertible.
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
using Integer = std::int64_t;

constexpr int exponent_index = 83048201;
constexpr int largest = 3*(1 << 26)-1;
constexpr int stride = 5*7*11*17;
constexpr int parallel = 16;
constexpr int capacity = ((1 << 26)+64*stride-1)/(64*stride);
constexpr int last_prime = 397;

static int residue(Integer x, int modulus) {
    int r = x % modulus;
    return r < 0 ? r+modulus : r;
}

static int inverse(int x, int modulus) {
    int a = residue(x,modulus), b = modulus;
    int u = 1, v = 0;
    while (b) {
        const int quotient = a/b;
        const int r = a-quotient*b;
        const int w = u-quotient*v;
        a = b;
        b = r;
        u = v;
        v = w;
    }
    if (a != 1) throw std::runtime_error("nonunit");
    return residue(u,modulus);
}

static int inverse_square_of_two(int n, int modulus) {
    // 4^(-n), including composite moduli.
    Integer value = 1, base = inverse(4,modulus);
    for (; n; n /= 2) {
        if (n%2) value = value*base % modulus;
        base = base*base % modulus;
    }
    return int(value);
}

// Set b=j+h, m=4j+3 and k=K-3r. Then
// (d / 2^(j-1-h))^2 = 32K-16^h u^2 - 96r - 4^(1+h-j)u.
// For modulus p the right side is -96(r-shift).
struct Shift {
    int p;
    int multiplier;
    int inverse96;

    Shift(int modulus, int j, int h)
        : p(modulus), multiplier(inverse_square_of_two(j-1-h,p)),
          inverse96(inverse(96,p)) {}

    int phase(Integer difference, int u) const {
        return residue((difference-Integer(multiplier)*u)*inverse96,p);
    }
};

// The wheel combines four prime tests in a single list of squares modulo
// their product. Remaining tests use distinct primes, in descending order.
static std::vector<int> wheel() {
    std::array<bool,stride> seen{};
    int factor = inverse(-96,stride);
    for (Integer x = 0; x < stride; ++x) seen[x*x*factor % stride] = true;
    std::vector<int> allowed;
    for (int x = 0; x < stride; ++x) {
        if (seen[x]) allowed.push_back(x);
    }
    if (allowed.size() != 648) throw std::runtime_error("wheel cardinality");
    return allowed;
}

struct Prime : Shift {
    std::vector<bool> valid;
    std::vector<Word> mask;
    int shift = 0;

    Prime(int modulus, int j, int h, bool packed) :
        Shift(modulus,j,h), valid(p) {
        const int factor = inverse(-96,p);
        for (Integer x = 0; x < p; ++x) valid[x*x*factor % p] = true;
        if (!packed) return;
        mask.resize(2*p+capacity);
        // Word w starts at position 64w in the progression of step stride.
        for (int w = 0; w < p; ++w) {
            for (int bit = 0; bit < 64; ++bit) {
                const int r = ((64*w+bit)*stride) % p;
                if (valid[r]) mask[w] |= Word{1} << bit;
            }
        }
        for (int w = p; w < int(mask.size()); ++w) mask[w] = mask[w-p];
    }
};

struct Totals {
    Integer rows = 0;
    Integer pairs = 0;
    Integer packed_hits = 0;
    Integer passed = 0;
    Integer sum = 0;

    void accept(int k) {
        ++passed;
        sum += k;
    }
};

struct ReverseScan {
    Shift base;
    std::vector<Prime> tests;
    std::vector<int> allowed = wheel();
    std::vector<std::array<int,parallel>> position;

    ReverseScan(int j, int h) : base(stride,j,h), position(stride) {
        for (int p = last_prime; p >= 5; p -= 2) {
            if (stride%p == 0) continue;
            int d = 3;
            while (d*d <= p && p%d) d += 2;
            if (d*d > p) tests.emplace_back(p,j,h,tests.size() < parallel);
        }
        // Precompute the offset in words corresponding to each possible r.
        for (int i = 0; i < parallel; ++i) {
            const int p = tests[i].p;
            const int factor = inverse(64*stride,p);
            for (int r = 0; r < stride; ++r) position[r][i] = r*factor % p;
        }
    }

    void row(int maximum, int u, Integer difference, Totals& total) {
        // All and only k with positive correction occur at 0<=r<count.
        const int count = int((difference+95)/96);
        ++total.rows;
        total.pairs += count;
        const int start = base.phase(difference,u);
        for (auto& t : tests) t.shift = t.phase(difference,u);
        std::array<const Word*,parallel> begin{};
        for (int i = 0; i < parallel; ++i) {
            const auto& t = tests[i];
            const int offset = t.shift*inverse(-64*stride,t.p) % t.p;
            begin[i] = t.mask.data()+offset;
        }
        for (int x : allowed) {
            int first = x+start;
            if (first >= stride) first -= stride;
            if (first >= count) continue;
            const int length = (count-first+stride-1)/stride;
            const int words = (length+63)/64;
            std::array<const Word*,parallel> source{};
            for (int i = 0; i < parallel; ++i) source[i] = begin[i]+position[first][i];
            std::array<Word,capacity> intersection;
            for (int w = 0; w < words; ++w) {
                Word combined = ~Word{0};
                for (int i = 0; i < parallel; ++i) combined &= source[i][w];
                intersection[w] = combined;
            }
            if (length%64) intersection[words-1] &= (Word{1} << (length%64))-1;
            for (int w = 0; w < words; ++w) {
                for (Word hits = intersection[w]; hits; hits &= hits-1) {
                    ++total.packed_hits;
                    const int r = first+stride*(64*w+std::countr_zero(hits));
                    int i = parallel;
                    while (i < int(tests.size())) {
                        const auto& t = tests[i];
                        if (!t.valid[residue(r-t.shift,t.p)]) break;
                        ++i;
                    }
                    if (i == int(tests.size())) total.accept(maximum-3*r);
                }
            }
        }
    }
};

static void check_small() {
    // Direct integer squares and forward k loops at m=35. The four classes
    // include both signs and both negative powers in the unscaled formula.
    constexpr int j = 8, maximum = 1350002;
    Totals total, direct;
    for (int h : {0,1,2,3}) {
        ReverseScan verify(j,h);
        const int b = j+h;
        for (int u : {-9,-1,15,23}) {
            const Integer difference = 32LL*maximum-(Integer(u)*u << (4*h));
            verify.row(maximum,u,difference,total);
            for (int k = 2; k <= maximum; k += 3) {
                const Integer value = (Integer(k) << (4*j+3-2*b))
                                    - (Integer(u)*u << (2*b-2))-u;
                if (value+u <= 0) continue;
                ++direct.pairs;
                const Integer root = Integer(std::sqrt(double(value)));
                if (root*root == value) direct.accept(k);
            }
            if (total.pairs != direct.pairs || total.passed != direct.passed ||
                total.sum != direct.sum) throw std::runtime_error("control failed");
        }
    }
    if (!direct.passed) throw std::runtime_error("no positive controls");
    std::cout << "direct control pairs, exact squares, k sum " << direct.pairs
              << ' ' << direct.passed << ' ' << direct.sum << '\n';
}

int main() {
    check_small();
    std::cout << "h rows pairs packed_hits passed cpu_seconds\n";
    Integer pairs = 0, rows = 0, hits = 0;
    for (int h = 8; h >= 0; --h) {
        const auto start = std::clock();
        ReverseScan verify(exponent_index,h);
        Totals total;
        // u = -1 or 15 modulo 24. Use a common signed interval since
        // (2^h)^4 u^2 < 32 K implies |u| < 80300 for every h.
        for (int z = -3350; z <= 3350; ++z) {
            for (int u : {24*z-1,24*z+15}) {
                if (std::abs(u) > (80300 >> (2*h))) continue;
                const Integer difference = 32LL*largest-(Integer(u)*u << (4*h));
                if (difference > 0) verify.row(largest,u,difference,total);
            }
        }
        std::cout << h << ' ' << total.rows << ' ' << total.pairs << ' '
                  << total.packed_hits << ' ' << total.passed << ' '
                  << double(std::clock()-start)/CLOCKS_PER_SEC << std::endl;
        if (total.passed) throw std::runtime_error("surviving square tests");
        pairs += total.pairs;
        rows += total.rows;
        hits += total.packed_hits;
    }
    std::cout << "all rows, pairs, packed hits " << rows << ' ' << pairs << ' ' << hits << '\n';
}
