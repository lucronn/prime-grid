// Host integration of the variable-base carry and the existing compressed transform.
// grid_phi10_step.py supplies the transform and CRT constants at build time.
#include <array>
#include <cassert>
#include <ctime>
#include <gmpxx.h>
#include <optional>
#include "grid_phi10_carry.h"
#include "grid_phi10_shift49.h"
#include "transform.inc"
#include "weights.inc"

namespace {
using namespace grid_phi10_carry;
using U128 = unsigned __int128;
using I128 = __int128;
using Row = std::array<I128, 4>;
constexpr int m = transform::degree;

I128 value(Digit x) {
    return I128(x.hi)*(I128(1) << 64) + x.lo;
}

I128 value(grid_phi10_shift49::Digit x) {
    return I128(x.hi)*(I128(1) << 49) + x.lo;
}

// Each transform entry represents 5*c/128. Undo the scale, combine the
// six CRT terms and center at zero. The sum fits in 183 bits.
Wide recover(const uint32_t* src, int stride) {
    U128 lo = 0, mid = 0;
    uint64_t hi = 0;
    for (int i = 0; i < 6; ++i) {
        const uint64_t t = uint64_t(src[i*stride])*weights[i] % transform::primes[i];
        lo += U128(t)*cofactors[i].lo;
        mid += U128(t)*cofactors[i].mid;
        hi += t*cofactors[i].hi;
    }
    mid += lo >> 64;
    hi += mid >> 64;
    const uint64_t multiple = (hi+modulus.hi/2)/modulus.hi;
    const U128 low_product = U128(modulus.lo)*multiple;
    const U128 middle_product = U128(modulus.mid)*multiple + (low_product >> 64)
                              + (uint64_t(lo) < uint64_t(low_product));
    return {uint64_t(lo-low_product), uint64_t(mid-middle_product),
            hi-multiple*modulus.hi-uint64_t(middle_product >> 64)
              -(uint64_t(mid) < uint64_t(middle_product))};
}

// Move one row across the W = B^m boundary, where W^4=W^3-W^2+W-1.
Row wrap(const Row& a) {
    return {-a[3], a[0]+a[3], a[1]-a[3], a[2]+a[3]};
}

// Try the five circular cuts in packed.joint order. Compare differences
// in the sum of squared distances divided by 2B, avoiding 160-bit squares.
Row center(Row& z, I128 radix) {
    Row residues{}, carry{};
    I128 sum = 0;
    for (int j = 0; j < 4; ++j) {
        const I128 a = j%2 ? -z[j] : z[j];
        carry[j] = (a >= radix) - (a < 0) - (a < -radix);
        residues[j] = a - carry[j]*radix;
        assert(residues[j] >= 0 && residues[j] < radix);
        sum += residues[j];
    }
    I128 best = 1, cut = 0;
    for (int index = 0; index < 5; ++index) {
        const I128 threshold = index < 4 ? residues[index] : 0;
        int k = 0;
        I128 upper = 0;
        for (I128 a : residues) {
            if (threshold && a >= threshold) {
                ++k;
                upper += a;
            }
        }
        const I128 cost = k*(5-k)/2*radix + k*sum - 5*upper;
        if (cost < best) {
            best = cost;
            cut = threshold;
        }
    }
    for (int j = 0; j < 4; ++j) {
        carry[j] += cut && residues[j] >= cut;
        if (j%2) carry[j] = -carry[j];
        assert(carry[j] >= -2 && carry[j] <= 2);
        z[j] -= carry[j]*radix;
        assert(-radix < z[j] && z[j] < radix);
    }
    return carry;
}

template<unsigned multiplier, class Check>
void carry(std::vector<uint32_t>& state, int height, const Params& params, Check check) {
    const int stride = 4*height;
    assert(height >= 4 && state.size() == size_t(6*stride));
    Row previous{}, high{}, older{}, correction{};
    const I128 radix = value(params.radix);
    std::optional<grid_phi10_shift49::Params> shifted;
    const I128 d = radix >> 49;
    if (radix == (d << 49) && 1234208654 <= d && d <= 1267207312)
        shifted = grid_phi10_shift49::make_params(uint32_t(d));
    // Three halo rows initialize both stages of carries for row zero.
    for (int pos = -3; pos < height; ++pos) {
        const int r = pos < 0 ? height+pos : pos;
        Row z{}, second{}, third{};
        if (!r) {
            previous = wrap(previous);
            correction = wrap(correction);
        }
        if (r < 2) older = wrap(older);
        for (int j = 0; j < 4; ++j) {
            const int index = r+j*height;
            const auto* input = state.data()+index;
            const Wide c = recover(input, stride);
            const Parts p = split<multiplier>(c.lo, c.mid, int64_t(c.hi), params);
            if (pos >= 0) check(index, c, p);
            if (shifted) {
                const auto fast = grid_phi10_shift49::split<multiplier>(input, *shifted, stride);
                assert(value(fast.first) == value(p.first));
                assert(value(fast.second) == value(p.second));
                assert(fast.third == p.third);
            }
            z[j] = value(p.first)+previous[j]+older[j];
            second[j] = value(p.second);
            third[j] = p.third;
        }
        previous = second;
        older = high;
        high = third;
        if (pos < -1) continue;
        const Row next = center(z, radix);
        if (pos >= 0) {
            for (int j = 0; j < 4; ++j) {
                const I128 digit = z[j]+correction[j];
                for (int f = 0; f < 6; ++f) {
                    const auto q = transform::primes[f];
                    const int rem = int(digit % q);
                    state[f*stride+j*height+r] = rem < 0 ? rem+int(q) : rem;
                }
            }
        }
        correction = next;
    }
}

constexpr int pattern[] = {-3,-4,-1,2,-2,-1,1,3};
constexpr int block_width = m/2;

// Independent squaring of eight constant blocks gives triangular weights.
struct Expected {
    int product[16]{};
    Expected() {
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j)
                product[i+j] += pattern[i]*pattern[j];
    }
    int raw(int i) const {
        if (i >= 8*m) return 0;
        const int block = i/block_width, offset = i%block_width;
        return (offset+1)*product[block] + (block ? (block_width-1-offset)*product[block-1] : 0);
    }
    int folded(int i) const {
        return raw(i)-raw(i+5*m) + (i/m%2 ? 1 : -1)*raw(4*m+i%m);
    }
};

mpz_class integer(Digit x) {
    return (mpz_class(long(x.hi)) << 64) + static_cast<unsigned long>(x.lo);
}

// Independently read the *output* using three unscaled fields, then check
// all six residues and the integer carry equations without using split().
void verify_output(const std::vector<uint32_t>& state, const mpz_class& radix,
                   const mpz_class& square, const Expected& reference) {
    using namespace transform;
    mpz_class modulus3 = 1;
    std::array<mpz_class, 3> crt;
    for (int f = 0; f < 3; ++f) modulus3 *= primes[f];
    assert(modulus3 > 2*(radix+4));
    for (int f = 0; f < 3; ++f) {
        mpz_class q = primes[f], part = modulus3/q, inverse;
        int ok = mpz_invert(inverse.get_mpz_t(), part.get_mpz_t(), q.get_mpz_t());
        assert(ok);
        crt[f] = part*inverse;
    }
    const mpz_class scaled = 11*square;
    auto difference = [&](int i) -> mpz_class {
        mpz_class digit = 0;
        for (int f = 0; f < 3; ++f) digit += state[f*size+i]*crt[f];
        digit %= modulus3;
        if (2*digit > modulus3) digit -= modulus3;
        assert(abs(digit) < radix+4);
        for (int f = 0; f < fields; ++f)
            assert(mpz_fdiv_ui(digit.get_mpz_t(), primes[f]) == state[f*size+i]);
        return scaled*reference.folded(i)-digit;
    };

    // If E_r = 11*c_r - digit_r, then E_r + k_(r-1) = B*k_r.
    // The first two rows determine the small incoming carry modulo B^2.
    const mpz_class period = radix*radix;
    std::array<mpz_class, 4> start, end;
    for (int j = 0; j < 4; ++j) {
        mpz_class k = -difference(j*m)-radix*difference(j*m+1);
        mpz_mod(k.get_mpz_t(), k.get_mpz_t(), period.get_mpz_t());
        if (2*k > period) k -= period;
        start[j] = k;
        for (int r = 0; r < m; ++r) {
            k += difference(j*m+r);
            assert(mpz_divisible_p(k.get_mpz_t(), radix.get_mpz_t()));
            mpz_divexact(k.get_mpz_t(), k.get_mpz_t(), radix.get_mpz_t());
        }
        end[j] = k;
    }
    // The carry at B^(4m) reduces using W^4 = W^3 - W^2 + W - 1.
    assert(start[0] == -end[3] && start[1] == end[0]+end[3]);
    assert(start[2] == end[1]-end[3] && start[3] == end[2]+end[3]);
    std::printf("Verified final carry equations for %d digits and %d field words\n", size, words);
}

void full(const Params& params) {
    using namespace transform;
    const mpz_class radix = integer(params.radix), unit = radix/5, square = unit*unit;
    std::vector<uint32_t> state(words);
    const auto start = std::clock();
    for (int f = 0; f < fields; ++f) {
        const U q = primes[f];
        const auto mix = constants(q, fifths[f]);
        const Compressed field(q);
        std::vector<Compressed::Root> roots_table(length);
        prepare<Compressed>(roots_table.data(), f);
        U* data = state.data()+f*size;
        for (int b = 0; b < 8; ++b) {
            const mpz_class digit = unit*pattern[b];
            const U residue = mpz_fdiv_ui(digit.get_mpz_t(), q);
            std::fill_n(data+block_width*b, block_width, residue);
        }
        columns<false>(data, field, mix, roots_table.data());
        middle(data, field, roots_table.data());
        columns<true>(data, field, mix, roots_table.data());
    }
    const Expected reference;
    assert(reference.folded(m-1) == 18*m);
    const mpz_class ring = mpz_class(1) << 192;
    int negative = 0;
    carry<11>(state, m, params, [&](int i, Wide c, const Parts& p) {
        const mpz_class expected = square*reference.folded(i);
        mpz_class exact;
        const uint64_t limbs[] = {c.lo, c.mid, c.hi};
        mpz_import(exact.get_mpz_t(), 3, -1, sizeof(uint64_t), 0, 0, limbs);
        if (c.hi >> 63) {
            exact -= ring;
            ++negative;
        }
        assert(exact == expected);
        assert(integer(p.first)+(integer(p.second)+p.third*radix)*radix == 11*expected);
        assert(2*integer(p.first) >= -radix && 2*integer(p.first) < radix);
        assert(2*integer(p.second) >= -radix && 2*integer(p.second) < radix);
    });
    assert(negative > 0);
    verify_output(state, radix, square, reference);
    if (mpz_divisible_2exp_p(radix.get_mpz_t(), 49) && (radix >> 49) <= 1267207312)
        std::printf("Shift-49 CRT and splits matched all %d coefficients\n", size);
    std::printf("Full step: %d coefficients, %d negative, %.3f CPU seconds including GMP\n",
                size, negative, double(std::clock()-start)/CLOCKS_PER_SEC);
}

} // namespace

int main(int argc, char** argv) {
    if (argc == 2) {
        const mpz_class b(argv[1]);
        const mpz_class upper = b >> 64;
        full(make_params(b.get_ui(), upper.get_ui()));
        return 0;
    }
    // Small-scale comparison with packed.carry in the Python driver.
    uint64_t header[4];
    while (std::fread(header, sizeof(uint64_t), 4, stdin) == 4) {
        const auto params = make_params(header[0], header[1]);
        const int height = header[2];
        assert(height >= 4 && height <= 256 && (header[3] == 1 || header[3] == 11));
        std::vector<uint32_t> state(24*height);
        assert(std::fread(state.data(), sizeof(uint32_t), state.size(), stdin) == state.size());
        const auto skip = [](int, Wide, const Parts&) {};
        if (header[3] == 1) carry<1>(state, height, params, skip);
        else carry<11>(state, height, params, skip);
        assert(std::fwrite(state.data(), sizeof(uint32_t), state.size(), stdout) == state.size());
    }
    assert(std::feof(stdin));
}
