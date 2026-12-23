// Compare a canonical six-field lazy image with an eleven-field d/2^64 image.
// Compile as a separate host translation unit with -DPACKED_D=<grid point>.
#include <cstddef>
#include <cstdint>
#include <utility>

namespace {
using I = int64_t;
using Z = __int128;
#ifdef DITHER_TEST_LENGTH
constexpr std::size_t n = DITHER_TEST_LENGTH;
#else
constexpr std::size_t n = 1u << 21;
#endif
static_assert(n && n <= (1u << 21) && !(n & (n-1)));
static_assert(3256033567u <= PACKED_D && PACKED_D <= 3536515888u);
constexpr Z C = Z(PACKED_D)*PACKED_D << 16;
constexpr Z lazy_limit = C/2 + (1 << 24) + 1;
constexpr uint32_t primes[] = {
    2130706433, 2113929217, 1012924417, 1004535809, 998244353, 985661441,
    975175681, 962592769, 950009857, 943718401, 935329793
};

// Three balanced signed words. The upper one has magnitude below 2^17.
struct Words {
    I low, mid, high;
    explicit Words(Z x) {
        constexpr I half = I(1) << 31;
        low = I(uint32_t(x+half))-half;
        x = (x-low) >> 32;
        mid = I(uint32_t(x+half))-half;
        high = I((x-mid) >> 32);
    }
};

template<I q>
constexpr I center(I x) {
    return x > q/2 ? x-q : x;
}

template<I q>
inline uint32_t canonical(I x) {
    const I r = x % q;
    return uint32_t(r < 0 ? r+q : r);
}

template<I q>
inline uint32_t ordinary(const Words& x) {
    constexpr I r = (I(1) << 32) % q;
    return canonical<q>(x.low + x.mid*center<q>(r) + x.high*center<q>(r*r % q));
}

// Reconstruct one signed C digit by mixed radix and check three spare fields.
bool read_lazy(const uint32_t* src, uint8_t parity, Z& x) {
    constexpr I p = 998244353, q = 985661441, r = 943718401;
    constexpr I inv_p = 657107549, inv_pq = 36297251;
    constexpr Z product = Z(p*q)*r;
    static_assert(p*inv_p % q == 1 && (p*q % r)*inv_pq % r == 1);
    static_assert(product > 2*lazy_limit);
    const I a = src[0], b = src[2*n], c = src[4*n];
    if (a >= p || b >= q || c >= r) return false;
    const I pair = a + p*((b+q-a%q)*inv_p % q);
    x = pair + Z(p*q)*((c+r-pair%r)*inv_pq % r);
    if (x > product/2) x -= product;
    if (x < -lazy_limit || x > lazy_limit || parity != (uint32_t(x)&1u)) return false;
    const Words words(x);
    return src[6*n] == ordinary<935329793>(words)
        && src[8*n] == ordinary<918552577>(words)
        && src[10*n] == ordinary<897581057>(words);
}

template<I q>
struct Field {
    // R=2^32. Since R divides (q-1)^2, this quotient is R^-1 mod q.
    static_assert((q-1)*(q-1) % (I(1) << 32) == 0);
    static constexpr I inv = ((q-1)*(q-1)) >> 32;
    static constexpr I inv2 = inv*inv % q;
    static constexpr I radix = C % q;
    static constexpr I step = (radix*radix % q)*inv2 % q;

    // Evaluate (u + C*v - incoming + B*outgoing)/R^2 without forming B.
    static uint32_t word(const Words& u, const Words& v, int incoming, int outgoing) {
        static_assert(Z(4)*(I(1) << 31)*(q/2) + ((1 << 17)+2)*q + (1 << 17) < (Z(1) << 63));
        const I sum = u.low*center<q>(inv2) + u.mid*center<q>(inv) + u.high
                    + v.low*center<q>(radix*inv2 % q) + v.mid*center<q>(radix*inv % q)
                    + v.high*radix;
        return canonical<q>(sum - incoming*inv2 + outgoing*step);
    }
};

using First = Field<primes[0]>;

constexpr bool distinct_transitions() {
    for (I x = -2; x <= 2; ++x)
        for (I y = -2; y <= 2; ++y)
            if ((x || y) && (x*First::inv2+y*First::step) % primes[0] == 0)
                return false;
    return true;
}
static_assert(distinct_transitions(), "first field must identify both carry signs");

bool transition(uint32_t target, uint32_t current, int incoming, int& outgoing) {
    const I delta = canonical<primes[0]>(I(target)-current+incoming*First::inv2);
    outgoing = int(delta == First::step)-int(delta == primes[0]-First::step);
    return delta == 0 || outgoing != 0;
}

template<std::size_t... j>
bool check_remaining(const uint32_t* image, const Words& u, const Words& v,
                     int incoming, int outgoing, std::index_sequence<j...>) {
    return ((image[(j+1)*n] == Field<primes[j+1]>::word(u, v, incoming, outgoing)) && ...);
}

bool in_range(Z low, Z high) {
    // Split B+(B>>19)+46000 into two base-C limbs. B=C^2 is divisible by 2^32.
    constexpr Z upper = C + (C >> 19);
    constexpr Z lower = (((C % (1 << 19))*C) >> 19) + 46000;
    static_assert(lower < C);
    if (high < 0) {
        high = -high;
        low = -low;
    }
    if (low < 0) {
        --high;
        low += C;
    }
    return high < upper || (high == upper && low <= lower);
}
} // namespace

bool dither_equivalent(const uint32_t* six, const uint8_t* six_parity,
                       const uint32_t* eleven, const uint8_t* eleven_parity) {
    if (!six || !six_parity || !eleven || !eleven_parity) return false;
    int initial = 0, incoming = 0;
    for (std::size_t i = 0; i < n; ++i) {
        Z u, v;
        if (!read_lazy(six+2*i, six_parity[2*i], u)
            || !read_lazy(six+2*i+1, six_parity[2*i+1], v)
            || eleven[i] >= primes[0]) return false;
        const Words low(u), high(v);
        const uint32_t current = First::word(low, high, 0, 0);
        int outgoing;
        if (!i) {
            for (initial = -1; initial <= 1; ++initial)
                if (transition(eleven[i], current, initial, outgoing)) break;
            if (initial > 1) return false;
            incoming = initial;
        } else if (!transition(eleven[i], current, incoming, outgoing)) {
            return false;
        }
        // The two digit bounds give |d-u-C*v| < 2(B-1), so every carry
        // is -1, 0 or 1. The eleven fields uniquely specify the predicted d.
        if (eleven_parity[i] != (uint32_t(u-incoming)&1u)
            || !in_range(u-incoming, v+C*outgoing)
            || !check_remaining(eleven+i, low, high, incoming, outgoing,
                                std::make_index_sequence<10>{})) return false;
        incoming = outgoing;
    }
    return incoming == -initial;
}
