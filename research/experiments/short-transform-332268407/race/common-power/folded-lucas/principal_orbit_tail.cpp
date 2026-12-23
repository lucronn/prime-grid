// Exact quadratic-residue sieve for the large v2(y) part of x^2 + y^2 = 1 + k*2^m.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using u64 = std::uint64_t;
using i64 = std::int64_t;
constexpr int target = 332192807;
constexpr int labels = 1 << 26;
constexpr int wheel = 5*7*11*13;
constexpr int words = (labels + 64*wheel-1)/(64*wheel);
constexpr int bulk = 14;
constexpr int limit = 397;

static int mod(i64 x, int p) {
    const int r = int(x % p);
    return r < 0 ? r+p : r;
}

static int power2(int n, int p) {
    int x = 2;
    int a = 1;
    while (n > 0) {
        if (n & 1) a = a*x % p;
        x = x*x % p;
        n >>= 1;
    }
    return a;
}

struct Test {
    int p;
    int scale;
    int square_term;
    int constant = 0;
    std::vector<bool> squares;
    std::vector<int> row_index;
    std::vector<u64> data;

    Test(int m, int b, int prime) :
        p(prime), scale(power2(m-2*b, p)), square_term(power2(2*b-2, p)),
        squares(p), row_index(p), data(p+words) {
        for (int x = 0; x < p; ++x) squares[x*x % p] = true;
        if (p <= 13) return;
        // A word at i tests 64 consecutive values spaced by the wheel.
        for (int i = 0; i < p; ++i) {
            row_index[i64(3)*scale*wheel*64*i % p] = i;
            for (int bit = 0; bit < 64; ++bit) {
                const int v = int(i64(3)*scale*wheel*(64*i+bit) % p);
                if (squares[v]) data[i] |= u64{1} << bit;
            }
        }
        for (int i = p; i < p+words; ++i) data[i] = data[i-p];
    }

    void set_shift(i64 u) {
        constant = mod(2*scale-square_term*u*u-u, p);
    }

    bool accepts(int t) const {
        return squares[(i64(3)*scale*t+constant) % p];
    }

    const u64* start(int t) const {
        return data.data()+row_index[(3*scale*t+constant) % p];
    }
};

static std::vector<Test> build(int m, int b) {
    std::vector<Test> tests;
    for (int p = 5; p <= limit; p += 2) {
        bool prime = true;
        for (int d = 3; d*d <= p; d += 2) {
            if (p % d == 0) prime = false;
        }
        if (prime) tests.emplace_back(m, b, p);
    }
    return tests;
}

struct Counts {
    u64 pairs = 0;
    u64 after_masks = 0;
    u64 passed = 0;
    u64 sum = 0;
    void record(int t) {
        ++passed;
        sum += t;
    }
};

// Cover the whole interval of label indices, allowing incomplete first and last words.
static Counts scan(std::vector<Test>& tests, i64 u, int begin, int end) {
    for (auto& f : tests) f.set_shift(u);
    Counts result;
    result.pairs = end-begin;
    for (int residue = 0; residue < wheel; ++residue) {
        if (!tests[0].accepts(residue) || !tests[1].accepts(residue) ||
            !tests[2].accepts(residue) || !tests[3].accepts(residue)) continue;
        const int first = begin+mod(residue-begin, wheel);
        if (first >= end) continue;
        const int size = (end-1-first)/wheel+1;
        const int length = (size+63)/64;
        std::array<const u64*,bulk> rows;
        for (int j = 0; j < bulk; ++j) rows[j] = tests[j+4].start(first % tests[j+4].p);
        for (int i = 0; i < length; ++i) {
            u64 bits = rows[0][i];
            for (int j = 1; j < bulk; ++j) bits &= rows[j][i];
            if (i == length-1 && size % 64) bits &= (u64{1} << (size%64))-1;
            while (bits) {
                ++result.after_masks;
                const int t = first+wheel*(64*i+std::countr_zero(bits));
                bits &= bits-1;
                std::size_t j = 4+bulk;
                while (j < tests.size() && tests[j].accepts(t)) ++j;
                if (j == tests.size()) result.record(t);
            }
        }
    }
    return result;
}

static void controls() {
    int cases = 0;
    u64 points = 0;
    u64 matches = 0;
    for (int m : {21, 29, 33, 35}) {
        int b = m/4+2;
        auto tests = build(m,b);
        for (int u : {-17, -9, -1, 7, 15, 23}) {
            for (int begin : {0, 577, 321045}) {
                const int end = begin+398161;
                const auto got = scan(tests,u,begin,end);
                Counts truth;
                for (int t = begin; t < end; ++t) {
                    const i64 square = (i64(2+3*t) << (m-2*b)) - (i64(u)*u << (2*b-2)) - u;
                    bool valid = true;
                    for (const auto& test : tests) {
                        if (!test.squares[mod(square, test.p)]) {
                            valid = false;
                            break;
                        }
                    }
                    if (valid) truth.record(t);
                }
                if (truth.passed != got.passed || truth.sum != got.sum)
                    throw std::runtime_error("direct residue checks disagree");
                ++cases;
                points += got.pairs;
                matches += got.passed;
            }
        }
    }
    if (!matches) throw std::runtime_error("no positive controls");
    std::cout << "controls cases, positions, positive " << cases << ' ' << points
              << ' ' << matches << '\n';
}

static void screen(int shift) {
    const auto start = std::clock();
    const int b = target/4+shift;
    const int power = 4*b-2-target;
    const i64 maximum = 3*labels-1;
    auto tests = build(target,b);
    int offsets = 0;
    Counts total;
    for (i64 a = 1; (a*a << std::max(power,0)) <= (maximum << std::max(-power,0)); a += 2) {
        const i64 u = (a % 8 == 7) ? a : -a;
        if (mod(u,8) != 7 || mod(u,3) == 1) continue;
        ++offsets;
        const int threshold = int((a*a << std::max(power,0)) >> std::max(-power,0));
        const int begin = (threshold+1)/3;
        const auto got = scan(tests,u,begin,labels);
        total.pairs += got.pairs;
        total.after_masks += got.after_masks;
        total.passed += got.passed;
        if (got.passed) std::cout << "residual " << b << ' ' << u << ' ' << got.passed << '\n';
    }
    std::cout << b << ' ' << offsets << ' ' << total.pairs << ' ' << total.after_masks
              << ' ' << total.passed << ' ' << double(std::clock()-start)/CLOCKS_PER_SEC
              << std::endl;
    if (total.passed) throw std::runtime_error("unresolved positive correction");
}

int main(int argc, char** argv) {
    const int floor = argc > 1 ? std::stoi(argv[1]) : 0;
    if (floor < 0 || floor > 8) throw std::runtime_error("expected shift 0 to 8");
    controls();
    std::cout << "b offsets pairs after_masks residual cpu_seconds\n";
    for (int j = 8; j >= floor; --j) screen(j);
}
