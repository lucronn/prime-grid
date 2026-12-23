// Single-core modular powering for 1 + B^d with a 159-bit radix.
// The production loop uses uint64 and 128-bit products. GMP constructs
// the constants and checks the answers outside the timed loop.
#include "grid_affine_word_residues.hpp"
#include "grid_heritage_ntt.hpp"

#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <ctime>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#ifdef NDEBUG
#error Build the experiment with assertions enabled.
#endif

using Word = unsigned long;
using grid::Double;
using Signed = __int128_t;
using Big = mpz_class;

constexpr unsigned channels = 6;
constexpr unsigned full = 1u << 21;
constexpr Word near = Word(1) << 57;
constexpr Word field[channels] = {
    144115188017135617, 144115187706757121, 144115187618676737,
    144115187216023553, 144115187035668481, 144115186825953281
};
constexpr Word nonresidue[channels] = {5, 3, 3, 3, 7, 3};
constexpr Word first = 41'974'809;
constexpr Word last = first+(1u<<23)-1;
const Big W("273992304024574539740328983693440");
static_assert(sizeof(unsigned long) == 8 && sizeof(long) == 8);

Word low_word(const Big& a) {
    return mpz_get_ui(a.get_mpz_t());
}

Big pow_int(const Big& x, unsigned e) {
    Big value;
    mpz_pow_ui(value.get_mpz_t(), x.get_mpz_t(), e);
    return value;
}

struct Digit {
    Word lo, mid;
    std::int64_t high;

    static Digit from(const Big& x) {
        Big bottom = x % (Big(1)<<192);
        if (bottom < 0) bottom += Big(1)<<192;
        const Big high = x >> 128;
        assert(mpz_fits_slong_p(high.get_mpz_t()));
        return {low_word(bottom), low_word(bottom >> 64), high.get_si()};
    }

    Big exact() const {
        return (Big(long(high)) << 128) + (Big(mid) << 64) + lo;
    }

    bool operator<(const Digit& other) const {
        return std::tie(high,mid,lo) < std::tie(other.high,other.mid,other.lo);
    }
};

// Accumulate products with one 128-bit signed accumulator per 64-bit column.
struct Columns {
    Signed lo = 0, mid = 0, high = 0;

    void add(const Digit& x, Signed scale) {
        lo += x.lo*scale;
        mid += x.mid*scale;
        high += x.high*scale;
    }

    void normalize() {
        mid += lo >> 64;
        high += mid >> 64;
        lo = Word(lo);
        mid = Word(mid);
    }

    Digit finish() {
        normalize();
        return {Word(lo), Word(mid), std::int64_t(high)};
    }
};

using Transform = GridTransform<57>;

class Square {
    const unsigned d;
    const Digit base, minimum, maximum;
    const Word reciprocal;
    Digit offset;
    std::vector<Transform> transforms;
    std::array<Digit,channels> lower{}, upper{};
    Digit q0, q1;
    Word q2;

    static Digit checked_base(unsigned length, const Big& b) {
        if (length < 8 || length > full || (length & (length-1)))
            throw std::invalid_argument("degree must be a power of two from 8 through 2^21");
        if (b < W*first*first || b > W*last*last || mpz_odd_p(b.get_mpz_t()))
            throw std::invalid_argument("radix outside tested range");
        return Digit::from(b);
    }

    struct Pieces {
        Columns low, high;
        Signed top = 0;
    };

    Pieces reconstruct(unsigned i) const {
        Pieces pieces;
        Word sum = near/2;
        for (unsigned j = 0; j < channels; ++j) {
            const Word r = transforms[j][i];
            sum += r;
            pieces.low.add(lower[j],r);
            pieces.high.add(upper[j],r);
        }
        const Signed m = sum >> 57;
        pieces.low.add(q0,-m);
        pieces.high.add(q1,-m);
        pieces.top = -m*q2;
        return pieces;
    }

    // Translate by 2^32*B+B/2 for an unsigned quotient. The actual
    // digit only needs to be within 2B/3, so one reciprocal suffices.
    Signed carry(Columns& a) const {
        constexpr Word bias = Word(1)<<32;
        a.add(offset,1);
        a.normalize();
        const Double head = (Double(a.high)<<34) + (Word(a.mid)>>30);
        const Double high_product = Double(Word(head>>64))*reciprocal
                                  + ((Double(Word(head))*reciprocal)>>64);
        const Signed q = Signed(high_product >> 64) - bias;
        a.add(offset,-1);
        a.add(base,-q);
        return q;
    }

public:
    Square(unsigned length, const Big& b)
        : d(length), base(checked_base(length,b)),
          minimum(Digit::from(-2*b/3)), maximum(Digit::from(2*b/3)),
          reciprocal(low_word((Big(1)<<222)/b)),
          offset(Digit::from((b<<32) + b/2)) {
        Big product = 1;
        for (Word q : field) product *= q;
        // Leave extra room for rounding the CRT sum with 2^57 denominators.
        assert(product > 3*d*pow_int(b,2));
        q0 = Digit::from(product % b);
        q1 = Digit::from(product/b % b);
        q2 = low_word(product/b/b);
        transforms.reserve(channels);
        for (unsigned j = 0; j < channels; ++j) {
            const Big complement = product/field[j];
            lower[j] = Digit::from(complement % b);
            upper[j] = Digit::from(complement/b);
            transforms.emplace_back(field[j],nonresidue[j],d,complement);
        }
    }

    void step(std::vector<Digit>& state, Word multiplier) {
        if (state.size() != d || (multiplier != 1 && multiplier != 3))
            throw std::invalid_argument("unsupported state or multiplier");
        for (const Digit& x : state)
            if (x < minimum || maximum < x)
                throw std::invalid_argument("digit outside the carry bound");
        for (auto& t : transforms) t.apply(state,multiplier);

        // Y and Z cross the last slot with a minus sign since B^d=-1.
        auto end = reconstruct(d-1);
        Columns high{-end.high.lo,-end.high.mid,-end.high.high};
        Signed previous = -end.top, older = -reconstruct(d-2).top;
        Signed incoming = 0;
        for (unsigned i = 0; i < d; ++i) {
            const auto c = reconstruct(i);
            Columns a{c.low.lo+high.lo+older, c.low.mid+high.mid, c.low.high+high.high};
            const Signed outgoing = carry(a);
            a.lo += incoming;
            state[i] = a.finish();
            high = c.high;
            older = previous;
            previous = c.top;
            incoming = outgoing;
        }
        Columns wrap;
        wrap.add(state[0],1);
        wrap.lo -= incoming;
        state[0] = wrap.finish();
    }
};

double cpu() { return double(std::clock())/CLOCKS_PER_SEC; }

Big evaluate(const std::vector<Digit>& state, const Big& b) {
    Big value = 0;
    for (auto it = state.rbegin(); it != state.rend(); ++it)
        value = value*b + it->exact();
    return value;
}

Big mod_positive(const Big& value, const Big& n) {
    Big r;
    mpz_mod(r.get_mpz_t(),value.get_mpz_t(),n.get_mpz_t());
    return r;
}

Digit random_digit(std::mt19937_64& rng, const Big& b) {
    Big x = (Big(Word(rng()))<<128) + (Big(Word(rng()))<<64) + Word(rng());
    return Digit::from(x % b - b/2);
}

void reduced() {
    std::mt19937_64 rng(20261219);
    unsigned trials = 0;
    for (Word t : {first, first+1, (first+last)/2, last}) {
        const Big b = W*t*t;
        for (unsigned d : {8,16,32,64,128,256,512}) {
            const Big n = pow_int(b,d)+1;
            Square plan(d,b);
            std::vector<Digit> v(d);
            for (unsigned i = 0; i < d; ++i) {
                if (i%4 == 0) v[i] = Digit::from(2*b/3);
                else if (i%4 == 1) v[i] = Digit::from(-2*b/3);
                else v[i] = random_digit(rng,b);
            }
            Big x = evaluate(v,b);
            for (int j = 0; j < 10; ++j) {
                const Word multiplier = j%2 ? 1 : 3;
                plan.step(v,multiplier);
                x = mod_positive(multiplier*x*x,n);
                assert(mod_positive(evaluate(v,b),n) == x);
                for (const Digit& z : v) assert(3*abs(z.exact()) <= 2*b);
                ++trials;
            }
        }
    }
    std::cout << "Checked full-radix reduced updates " << trials << '\n';
}

// An actual binary power from three. The leading bit is already in x.
Big stream(Word t, unsigned d, const Big& exponent) {
    if (exponent <= 0) throw std::invalid_argument("a positive exponent is required");
    const Big b = W*t*t, n = pow_int(b,d)+1;
    const unsigned bits = mpz_sizeinbase(exponent.get_mpz_t(),2);
    Square plan(d,b);
    std::vector<Digit> x(d);
    x[0] = Digit::from(3);
    for (unsigned i = bits-1; i > 0; --i) {
        const Word mult = mpz_tstbit(exponent.get_mpz_t(),i-1) ? 3 : 1;
        plan.step(x,mult);
    }
    Big answer = mod_positive(evaluate(x,b),n);
    Big expected, three = 3;
    mpz_powm(expected.get_mpz_t(),three.get_mpz_t(),exponent.get_mpz_t(),n.get_mpz_t());
    assert(answer == expected);
    return answer;
}

void complete_chains() {
    auto run = [](Word t, unsigned d, unsigned power) {
        const Big b = W*t*t;
        const Big z = stream(t,d,pow_int(b,power));
        std::cout << "checkpoint " << t << ' ' << d << ' ' << power
                  << ' ' << z.get_str(16) << '\n';
    };
    for (Word t : {first, first+1, last}) run(t,32,30);
    run(41'974'840,8,6);
    run(41'975'366,16,14);
    run(41'975'366,16,10);  // Standalone checkpoint for the quarter-length check.
}

// If the difference is k*(B^d+1), recover k modulo B² from the first
// two coefficients. Check the equality exactly, digit by digit.
template<typename Difference>
void verify_columns(const std::vector<Digit>& state, const Big& b, Difference difference) {
    const Big b2 = b*b;
    Big k = mod_positive(difference(0)+b*difference(1),b2);
    if (2*k > b2) k -= b2;
    Big rem, c = -k;
    for (unsigned i = 0; i < state.size(); ++i) {
        assert(3*abs(state[i].exact()) <= 2*b);
        c += difference(i);
        mpz_tdiv_qr(c.get_mpz_t(),rem.get_mpz_t(),c.get_mpz_t(),b.get_mpz_t());
        assert(rem == 0);
    }
    assert(c == k);
}

// Independently recover the whole expected polynomial, including sign wraps,
// from a dense repeated input block and an ordinary small schoolbook square.
void check_periodic(const std::vector<Digit>& state, const std::vector<Digit>& tile,
                    const Big& b, Word multiplier) {
    const unsigned d = state.size(), p = tile.size(), repeats = d/p;
    assert(d%p == 0 && d >= 4);
    std::vector<Big> a(p), h(2*p);
    for (unsigned i = 0; i < p; ++i) a[i] = tile[i].exact();
    for (unsigned i = 0; i < p; ++i)
        for (unsigned j = 0; j < p; ++j) h[i+j] += a[i]*a[j];
    auto difference = [&](unsigned i) -> Big {
        const long s = 2*long(i/p)-long(repeats);
        const unsigned j = i%p;
        return multiplier*((s+2)*h[j]+s*h[j+p])-state[i].exact();
    };
    verify_columns(state,b,difference);
}

// M*x_i = B*a_{i+1} - a_i telescopes to M*x(B) = -a_d-1 mod B^d+1.
// The denominator is prime and B has order M-1 on the benchmark input.
constexpr long divisor = 2'147'483'629;
Big rational_input(std::vector<Digit>& state, const Big& b) {
    const Big m = divisor;
    Big inv;
    if (!mpz_invert(inv.get_mpz_t(),b.get_mpz_t(),m.get_mpz_t()))
        throw std::invalid_argument("radix is not invertible modulo the test denominator");
    const long inverse = inv.get_si();
    long previous = 1;
    for (Digit& x : state) {
        long next = previous*inverse % divisor;
        if (next > divisor/2) next -= divisor;
        if (next < -divisor/2) next += divisor;
        const Big a = b*next-previous;
        assert(mpz_divisible_ui_p(a.get_mpz_t(),divisor));
        x = Digit::from(a/divisor);
        previous = next;
    }
    assert(previous != -1);
    return -previous-1;
}

void benchmark(unsigned d, Word t) {
    const Big b = W*t*t;
    std::mt19937_64 rng(t);
    const double start = cpu();
    Square plan(d,b);
    const double setup = cpu()-start;
    std::vector<Digit> state(d), tile(128);
    for (auto& a : tile) a = random_digit(rng,b);
    for (unsigned i = 0; i < d; ++i) state[i] = tile[i%tile.size()];
    const double ready = cpu();
    plan.step(state,3);
    const double done = cpu();
    check_periodic(state,tile,b,3);
    std::cout << "timings " << d << ' ' << t << ' ' << setup << ' ' << done-ready;
    Big numerator = rational_input(state,b), denominator = divisor;
    for (Word multiplier : {3,1}) {
        const double dense = cpu();
        plan.step(state,multiplier);
        const double elapsed = cpu()-dense;
        numerator = multiplier*numerator*numerator;
        denominator *= denominator;
        verify_columns(state,b,[&](unsigned i) -> Big {
            return denominator*state[i].exact() - (i == 0 ? numerator : Big(0));
        });
        std::cout << ' ' << elapsed;
    }
    std::cout << '\n';
}

int main(int argc, char** argv) {
    const bool large = argc == 2 && std::string(argv[1]) == "--full";
    if (!large && argc != 1) return 2;
    reduced();
    complete_chains();
    benchmark(large ? full : (1u<<14),first+1);
    if (large) benchmark(full,first);
    return 0;
}
