// One exact x -> c*x^2 mod (B^d+1) update, with B = 2^40 times an odd 40-bit t.
#include "grid_heritage_ntt.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <ctime>
#include <iostream>
#include <random>
#include <string>

#ifdef NDEBUG
#error The replay requires assertions.
#endif

using Word = unsigned long;
using Signed = __int128_t;
using grid::Double;
using Big = mpz_class;
static_assert(sizeof(Word) == 8);

constexpr Word R = Word(1) << 40;
constexpr unsigned full = 1u << 22;
constexpr Word first = 631'959'811'537;
constexpr Word upper = 1'099'188'689'243;
constexpr std::array<Word,3> fields{
    2'305'843'009'196'916'737, 2'305'843'009'146'585'089, 2'305'843'009'071'087'617
};

Big exact(Signed value) {
    return (Big(long(value >> 64)) << 64) + Word(value);
}

Signed unpack(const Big& value) {
    const Big high = value >> 64;
    assert(value >= 0 && mpz_fits_slong_p(high.get_mpz_t()));
    return Signed(high.get_si())*(Signed(1) << 64) + value.get_ui();
}

// Represents lo + R*mid + B*high. Keeping the three sums separate
// avoids materializing the signed 183-bit convolution coefficient.
struct Parts {
    Signed lo = 0, mid = 0, high = 0;

    static Parts split(const Big& value, const Big& base) {
        const Signed low = unpack(value % base);
        return {low % R, low >> 40, unpack(value/base)};
    }

    void add(const Parts& a, Signed weight) {
        lo += a.lo*weight;
        mid += a.mid*weight;
        high += a.high*weight;
    }
};

class MenuSquare {
    const unsigned d;
    const Word t;
    const Signed base;
    Word reciprocal;
    std::vector<GridTransform<61>> transforms;
    std::array<Parts,3> pieces;
    Parts product;

    Parts coefficient(unsigned i) const {
        Parts result;
        Word sum = Word(1)<<60;
        for (unsigned j = 0; j < fields.size(); ++j) {
            const Word r = transforms[j][i];
            sum += r;
            result.add(pieces[j],r);
        }
        // Round sum r_j / p_j to identify the centered CRT representative.
        result.add(product,-Signed(sum >> 61));
        return result;
    }

    Signed normalize(Parts a, Signed incoming, Signed& digit) const {
        constexpr Signed bias = Signed(1)<<32;
        // Add B/2 exactly, including the half unit from odd t.
        a.lo += R/2;
        const Signed z = a.mid + (a.lo >> 40) + (t >> 1) + bias*t;
        assert(z >= 0 && z < (Signed(1)<<103));
        // floor(z * floor(2^103/t) / 2^103) is at most one too small.
        const Double high = Double(Word(z >> 64))*reciprocal
                          + ((Double(Word(z))*reciprocal) >> 64);
        Signed q = Signed(high >> 39);
        Signed rem = z-q*t;
        if (rem >= t) {
            rem -= t;
            ++q;
        }
        assert(0 <= rem && rem < t && q-bias < (Signed(1)<<63));
        digit = rem*R + (Word(a.lo) & (R-1)) - base/2 + incoming;
        return q-bias;
    }

public:
    MenuSquare(unsigned length, Word odd) : d(length), t(odd), base(Signed(t)*R) {
        assert(t > R/2 && t < R && (t&1));
        reciprocal = Word((Double(1)<<103)/t);
        const Big b = exact(base);
        Big q = 1;
        for (Word p : fields) q *= p;
        product = Parts::split(q,b);
        transforms.reserve(fields.size());
        for (unsigned j = 0; j < fields.size(); ++j) {
            const Big complement = q/fields[j];
            pieces[j] = Parts::split(complement,b);
            transforms.emplace_back(fields[j],3,d,complement);
        }
    }

    void step(std::vector<Signed>& state, Word multiplier) {
        assert(state.size() == d && (multiplier == 1 || multiplier == 3));
        const Signed bound = base/2+(Signed(1)<<63);
        for (Signed x : state) assert(-bound <= x && x <= bound);
        for (auto& transform : transforms) transform.apply(state,multiplier);
        // H_{d-1} and the last carry both cross B^d = -1.
        Signed previous = -coefficient(d-1).high;
        Signed incoming = 0;
        for (unsigned i = 0; i < d; ++i) {
            Parts a = coefficient(i);
            a.lo += previous;
            previous = a.high;
            incoming = normalize(a,incoming,state[i]);
        }
        state[0] -= incoming;
    }
};

Big evaluate(const std::vector<Signed>& state, const Big& b, const Big& n) {
    Big value = 0;
    for (auto it = state.rbegin(); it != state.rend(); ++it) value = b*value + exact(*it);
    mpz_mod(value.get_mpz_t(),value.get_mpz_t(),n.get_mpz_t());
    return value;
}

Big modulus(Word t, unsigned d) {
    const Big b = Big(t)<<40;
    Big n;
    mpz_pow_ui(n.get_mpz_t(),b.get_mpz_t(),d);
    return n+1;
}

void reduced() {
    std::mt19937_64 rng(20261219);
    unsigned trials = 0;
    for (Word t : {R/2+1, first, upper, R-1}) {
        const Signed b = Signed(t)*R;
        const Signed bound = b/2+(Signed(1)<<63);
        for (unsigned d : {8,16,32,64,128,256,512}) {
            MenuSquare plan(d,t);
            const Big n = modulus(t,d);
            std::vector<Signed> state(d);
            for (unsigned i = 0; i < d; ++i) {
                const Double sample = (Double(rng())<<64) + rng();
                state[i] = Signed(sample % Double(b))-b/2;
                if (i%4 == 0) state[i] = bound;
                if (i%4 == 1) state[i] = -bound;
            }
            Big x = evaluate(state,exact(b),n);
            for (unsigned j = 0; j < 10; ++j) {
                const Word c = j%2 ? 1 : 3;
                plan.step(state,c);
                for (Signed digit : state) assert(-bound <= digit && digit <= bound);
                x = c*x*x % n;
                assert(evaluate(state,exact(b),n) == x);
                ++trials;
            }
        }
    }
    std::cout << "updates " << trials << '\n';
}

void proth(Word t, unsigned d) {
    const Big n = modulus(t,d), e = (n-1)/2, three = 3;
    MenuSquare plan(d,t);
    std::vector<Signed> state(d);
    state[0] = 3;
    for (unsigned i = mpz_sizeinbase(e.get_mpz_t(),2)-1; i; --i)
        plan.step(state,mpz_tstbit(e.get_mpz_t(),i-1) ? 3 : 1);
    const Big x = evaluate(state,Big(t)<<40,n);
    Big expected;
    mpz_powm(expected.get_mpz_t(),three.get_mpz_t(),e.get_mpz_t(),n.get_mpz_t());
    assert(x == expected);
    std::cout << "power " << t << ' ' << d << ' ' << x.get_str(16) << '\n';
}

// Check den*x - num = k*(B^d+1) using ordinary GMP arithmetic.
// Estimate k with the top three digits, then require exact equality
// at every digit and at the final carry, irrespective of that estimate.
void verify(const std::vector<Signed>& state, const Big& b, const Big& num, const Big& den) {
    const unsigned d = state.size();
    Big head = 0;
    for (unsigned j = 0; j < 3; ++j) head = head*b + exact(state[d-1-j]);
    const Big b3 = b*b*b;
    const Big scaled = head*den+b3/2;
    Big k;
    mpz_fdiv_q(k.get_mpz_t(),scaled.get_mpz_t(),b3.get_mpz_t());
    const Signed bound = unpack(b)/2 + (Signed(1)<<63);
    Big carry = -num-k, remainder;
    for (Signed x : state) {
        assert(-bound <= x && x <= bound);
        carry += den*exact(x);
        mpz_tdiv_qr(carry.get_mpz_t(),remainder.get_mpz_t(),carry.get_mpz_t(),b.get_mpz_t());
        assert(remainder == 0);
    }
    assert(carry == k);
}

constexpr long m = 2'147'483'629;

// m*x_i = B*a_{i+1} - a_i, so m*x = -a_d-1 after the wrap.
Big dense_input(std::vector<Signed>& state, Signed b) {
    const Big base = exact(b), den = m;
    Big inverse;
    const int ok = mpz_invert(inverse.get_mpz_t(),base.get_mpz_t(),den.get_mpz_t());
    assert(ok);
    long previous = 1;
    for (auto& x : state) {
        long next = previous*inverse.get_si() % m;
        if (next > m/2) next -= m;
        if (next < -m/2) next += m;
        const Signed raw = b*next-previous;
        assert(raw % m == 0);
        x = raw/m;
        previous = next;
    }
    assert(previous != -1);
    return -previous-1;
}

double cpu() { return double(std::clock())/CLOCKS_PER_SEC; }

void bench(unsigned d, Word t) {
    const Signed b = Signed(t)*R;
    const double start = cpu();
    MenuSquare plan(d,t);
    const double setup = cpu()-start;
    std::vector<Signed> state(d);
    if (t == upper) {
        // Constant maximal digits bring a coefficient close to the CRT limit.
        const Signed x = b/2+(Signed(1)<<63);
        std::fill(state.begin(),state.end(),x);
        const Big num = -2*exact(x), den = exact(b)-1;
        plan.step(state,3);
        verify(state,exact(b),3*num*num,den*den);
        std::cout << "edge " << d << ' ' << t << '\n';
        return;
    }
    Big numerator = dense_input(state,b), denominator = m;
    std::cout << "timings " << d << ' ' << t << ' ' << setup;
    for (Word c : {3,1}) {
        const double ready = cpu();
        plan.step(state,c);
        const double elapsed = cpu()-ready;
        numerator = c*numerator*numerator;
        denominator *= denominator;
        verify(state,exact(b),numerator,denominator);
        std::cout << ' ' << elapsed;
    }
    std::cout << '\n';
}

int main(int argc, char** argv) {
    const bool large = argc == 2 && std::string(argv[1]) == "--full";
    if (!large && argc != 1) return 2;
    reduced();
    proth(first,8);
    proth(632'773'861'841,8);
    proth(first,16);
    proth(632'010'689'681,16);
    const unsigned d = large ? full : 1u<<14;
    bench(d,first);
    bench(d,upper);
}
