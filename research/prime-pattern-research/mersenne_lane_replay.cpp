// Full-length M19 auxiliary transforms. Feed the decoder independent, known CRT residues.
#define MERSENNE_AUXILIARY_M19
#include "mersenne_radix_oracle.hpp"

#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <numeric>

#ifdef NDEBUG
#error The correction replay requires assertions.
#endif

using oracle::Pair;
using Wide = __int128_t;
using i64 = std::int64_t;
using u32 = std::uint32_t;

constexpr u32 n = 10u << 20;
constexpr u32 prime = oracle::detail::p;
constexpr Wide q = Wide((1u << 31)-1)*((1ull << 61)-1);
constexpr i64 slack = 1 << 25;
static_assert(prime == 524287 && n % 19 == 2 && q % prime == 61425);

static u32 residue(i64 x) {
    const i64 a = x % prime;
    return u32(a < 0 ? a+prime : a);
}

static u32 phase(u32 k, u32 p) {
    return (n-std::uint64_t(k)*p % n) % n;
}

static u32 weight(u32 f) {
    return 1u << (10*f % 19);
}

// Products negate x and subtract one from its constant digit.
static i64 digit(u32 f, u32 p) {
    return -(i64(1) << (p/n-1+(f < p%n)))-slack+1;
}

static Wide endpoint_square(u32 f, u32 p) {
    // Count i+j=f and i+j=f+n in the phase domain. The latter terms weigh two.
    const i64 r = p%n;
    const Wide h = i64(1) << (p/n-1);
    const Wide small = h+slack-1;
    auto triangle = [r](i64 sum) {
        return std::max<i64>(0, r-std::abs(sum-(r-1)));
    };
    const i64 one_big = r+std::max<i64>(0, r-1-f);
    const i64 both_big = triangle(f)+2*triangle(f+n);
    return small*small*(2*n-1-f) + 2*h*small*one_big + h*h*both_big;
}

static u32 address(u32 i, u32 length) {
    const u32 pair = i/2;
    return pair%5*length + pair%length;
}

// Keep only one unpacked binary row in scratch during a pass.
class Surface {
    std::vector<u32> low;
    std::vector<std::uint8_t> high;

public:
    explicit Surface(u32 pairs) : low(pairs), high(pairs) {}

    Pair read(u32 i) const {
        return {(low[i]&65535) | ((u32(high[i])&7)<<16),
                (low[i]>>16) | ((u32(high[i])>>3)<<16)};
    }

    void write(u32 i, Pair x) {
        assert(x.a < prime && x.b < prime);
        low[i] = (x.a&65535) | (x.b<<16);
        high[i] = std::uint8_t((x.a>>16) | ((x.b>>16)<<3));
    }

    void binary(u32 length, const std::vector<Pair>& powers, bool inverse) {
        std::vector<Pair> row(length);
        for (u32 base = 0; base < low.size(); base += length) {
            for (u32 i = 0; i < length; ++i) row[i] = read(base+i);
            oracle::detail::transform(row.data(),length,powers,inverse);
            for (u32 i = 0; i < length; ++i) write(base+i,row[i]);
        }
    }
};

struct Frequency {
    std::array<Pair,5> even, odd;

    Frequency(const Surface& plane, u32 length, u32 k, u32 partner) {
        using namespace oracle::detail;
        for (u32 r = 0; r < 5; ++r) {
            const Pair x = plane.read(r*length+k);
            const Pair y = conjugate(plane.read(r*length+partner));
            even[r] = half(add(x,y));
            const Pair diff = half(sub(x,y));
            odd[r] = {diff.b,reduce(prime-diff.a)};
        }
    }
};

// Direct five-term sums test the odd dimension independently of the Python quadratic split.
static void convolution(Surface& a, Surface& b, u32 length, Pair root, bool product) {
    using namespace oracle::detail;
    std::vector<Pair> powers(length/2+1);
    powers[0] = {1,0};
    for (u32 k = 1; k < powers.size(); ++k) powers[k] = mul(powers[k-1],root);
    assert((powers.back() == Pair{prime-1,0}));
    assert((mul(root,conjugate(root)) == Pair{1,0}));
    a.binary(length,powers,false);
    if (product) b.binary(length,powers,false);
    for (u32 k = 0; k <= length/2; ++k) {
        const u32 partner = (length-k) % length;
        const Frequency x(a,length,k,partner);
        const Frequency y = product ? Frequency(b,length,k,partner) : x;
        for (u32 r = 0; r < 5; ++r) {
            Pair even{}, odd{}, shifted{};
            for (u32 s = 0; s < 5; ++s) {
                const u32 t = (r+5-s) % 5;
                even = add(even,mul(x.even[s],y.even[t]));
                odd = add(odd,mul(x.even[s],y.odd[t]));
                if (product) odd = add(odd,mul(x.odd[s],y.even[t]));
                shifted = add(shifted,mul(x.odd[s],y.odd[(t+4)%5]));
            }
            if (!product) odd = add(odd,odd);
            even = add(even,mul(shifted,powers[k]));
            const Pair imag{reduce(prime-odd.b),odd.a};
            a.write(r*length+k,add(even,imag));
            if (k != partner) a.write(r*length+partner,conjugate(sub(even,imag)));
        }
    }
    a.binary(length,powers,true);
}

enum class Operation { square, parity_square, multiply };

static void replay(u32 p, u32 fold, Pair root, Operation op) {
    const u32 m = n/fold, length = m/10;
    const bool product = op == Operation::multiply;
    const bool parity = op == Operation::parity_square;
    assert(std::gcd(n,p) == 1 && (fold == 2 || fold == 4 || fold == 8));
    Surface a(m/2), b(product ? m/2 : 0);
    for (u32 i = 0; i < m; i += 2) {
        i64 x[2]{}, y[2]{};
        for (u32 j = i; j < n; j += m) {
            for (u32 s = 0; s < 2; ++s) {
                const u32 f = phase(j+s,p);
                const i64 v = digit(f,p);
                x[s] += v*weight(f);
                if (product) y[s] += (-v-(j+s == 0))*weight(f);
            }
        }
        const u32 pos = address(i,length);
        a.write(pos,{residue(x[0]),residue(x[1])});
        if (product) b.write(pos,{residue(y[0]),residue(y[1])});
    }
    convolution(a,b,length,root,product);
    const Wide unit = parity ? 2*q : q;
    const i64 inv_unit = parity ? 162928 : 325856;
    assert(unit*inv_unit % prime == 1);
    u32 bias = 0;
    std::array<u32,8> shift{}, half{};
    for (u32 j = 0; j < fold; ++j) {
        shift[j] = 10*(j*m) % 19;
        half[j] = 1u << (19/fold-1+(j < 19%fold));
        bias += half[j] << shift[j];
    }
    u32 outside = 0, changed = 0;
    for (u32 i = 0; i < m; ++i) {
        const Pair pair = a.read(address(i,length));
        i64 remaining = (i&1) ? pair.b : pair.a;
        const u32 subphase = phase(i,p) % m;
        std::array<Wide,8> exact{}, base{};
        for (u32 k = i; k < n; k += m) {
            const u32 f = phase(k,p), j = f/m;
            assert(f % m == subphase);
            const Wide c = product ? -endpoint_square(f,p)-digit(f,p) : endpoint_square(f,p);
            exact[j] = c;
            Wide r = c % q;
            if (r < 0) r += q;
            // All endpoint digits are odd. The square's coefficient parity is 1 at even k.
            if (parity && (r&1) != (1-(k&1))) {
                r += q;
                ++changed;
            }
            base[j] = r;
            remaining -= i64(r % prime)*weight(f);
            outside += (c >= (Wide(1) << 95) || c < -(Wide(1) << 95));
        }
        const u32 unweight = 1u << ((19-10*subphase%19)%19);
        const u32 packed = residue(i64(residue(remaining*inv_unit))*unweight+bias);
        assert(packed != 0);
        for (u32 j = 0; j < fold; ++j) {
            const i64 d = i64((packed >> shift[j]) & (2*half[j]-1))-half[j];
            assert(base[j]+d*unit == exact[j]);
        }
    }
    std::cout << "PASS p=" << p << " D=" << fold << (product ? " product" : " square")
              << " coefficients=" << n << " beyond_i96=" << outside
              << " parity_changes=" << changed << std::endl;
}

int main() {
    constexpr Pair root8{227330,479828}, root4{230686,41942}, root2{104858,209714};
    replay(371326717, 8, root8, Operation::square);
    replay(371326717, 8, root8, Operation::multiply);
    replay(376569629, 8, root8, Operation::parity_square);
    replay(377339761, 8, root8, Operation::parity_square);
    replay(383909501, 4, root4, Operation::multiply);
    replay(389151821, 4, root4, Operation::parity_square);
    replay(389151821, 2, root2, Operation::multiply);
    replay(408944629, 2, root2, Operation::square);
    replay(408944629, 2, root2, Operation::multiply);
}
