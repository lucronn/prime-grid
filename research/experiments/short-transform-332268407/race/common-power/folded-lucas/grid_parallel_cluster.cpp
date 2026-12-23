#include <arm_neon.h>
#include <gmpxx.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <memory>
#include <vector>

#ifdef NDEBUG
#error "Enable all interval and differential checks."
#endif

// Four Proth tests share one power-of-two transform schedule.
// All arithmetic in a lane is exact. Unsigned wrap is intentional.
using Word = uint32_t;
using Quad = uint32x4_t;
constexpr Word prime = 998244353;

Word power(Word a, Word exponent) {
    uint64_t x = 1;
    while (exponent) {
        if (exponent & 1)
            x = x*a % prime;
        a = uint64_t(a)*a % prime;
        exponent >>= 1;
    }
    return Word(x);
}

struct Twiddle {
    Word value;
    Word ratio;
    explicit Twiddle(Word w = 1) : value(w), ratio((uint64_t(w) << 32)/prime) {}
};

template<class T> T lanes(Word n) {
    if constexpr (sizeof(T) == sizeof(Word))
        return n;
    else
        return vdupq_n_u32(n);
}

Word high(Word a, Word b) { return Word((uint64_t(a)*b) >> 32); }

Quad high(Quad a, Quad b) {
    auto low = vmull_u32(vget_low_u32(a), vget_low_u32(b));
    auto top = vmull_high_u32(a, b);
    return vuzp2q_u32(vreinterpretq_u32_u64(low), vreinterpretq_u32_u64(top));
}

Word smaller(Word a, Word b) { return std::min(a,b); }
Quad smaller(Quad a, Quad b) { return vminq_u32(a,b); }
Word maximum(Word a) { return a; }
Word maximum(Quad a) { return vmaxvq_u32(a); }

// A precomputed quotient keeps the product in [0,2*prime).
template<class T> T times(T a, Twiddle w) {
    return a*w.value-high(a, lanes<T>(w.ratio))*prime;
}

// Return a^2 / 2^32 modulo prime, corrected in the final inverse scale.
template<class T> T spectral_square(T a) {
    static_assert(prime*(2u-prime) == 1);
    T q = a*a*(2u-prime);
    return high(a,a)+prime-high(q, lanes<T>(prime));
}

// Forward decimation in frequency and inverse decimation in time.
template<int H> struct Plan {
    static constexpr int length = 2*H;
    static_assert(4ull*prime < (1ull << 32));
    static_assert((H & (H-1)) == 0 && H >= 4);
    static_assert(H <= 65536);
    std::array<Twiddle, length> forward, inverse;
    Twiddle normalize = Twiddle((uint64_t(1) << 32)/length % prime);

    Plan() {
        for (int half = 1; half <= H; half *= 2) {
            Word root = power(3, (prime-1)/(2*half));
            Word back = power(root, prime-2);
            for (int j = 1; j < half; ++j) {
                forward[half+j] = Twiddle(power(root,j));
                inverse[half+j] = Twiddle(power(back,j));
            }
        }
    }

    template<bool undo, class T> void transform(std::array<T,length>& data) const {
        for (int half = undo ? 2 : H/2; half >= 2 && half <= H;
             half = undo ? half*2 : half/2) {
            for (int start = 0; start < length; start += 2*half) {
                for (int j = 0; j < half; ++j) {
                    T a = data[start+j], b = data[start+half+j];
                    if constexpr (undo) {
                        a = smaller(a, a-2*prime);
                        b = times(b, inverse[half+j]);
                        data[start+j] = a+b;
                        data[start+half+j] = a+2*prime-b;
                    } else {
                        data[start+j] = smaller(a+b, a+b-2*prime);
                        data[start+half+j] = times(a+2*prime-b, forward[half+j]);
                    }
                }
            }
        }
    }

    template<class T> void step(std::array<T,H>& x, T k, T scale) const {
        std::array<T,length> z;
        T norm = lanes<T>(0);
        for (int i = 0; i < H; ++i) {
            if constexpr (2u*H*128*128 >= prime)
                norm += x[i]*x[i];
            z[i] = x[i]+((-(x[i] >> 31)) & prime);
            // The upper half of the padded input is zero.
            z[i+H] = times(z[i], forward[H+i]);
        }
        if constexpr (2u*H*128*128 >= prime)
            assert(maximum(norm) <= prime/2);
        transform<false>(z);
        // Fuse the last forward, both squares and the first inverse stage.
        for (int i = 0; i < length; i += 2) {
            T a = z[i], b = z[i+1];
            T sum = spectral_square(smaller(a+b, a+b-2*prime));
            T difference = spectral_square(smaller(a-b, a-b+2*prime));
            z[i] = sum+difference;
            z[i+1] = sum+2*prime-difference;
        }
        transform<true>(z);
        T carry = lanes<T>(0);
        for (auto& coefficient : z) {
            T v = times(coefficient,normalize);
            v = smaller(v, v-prime);
            T negative = (lanes<T>(prime/2)-v) >> 31;
            T digit = (v-((-negative)&prime))*scale+carry;
            coefficient = digit & 255u;
            carry = ((digit ^ 0x80000000u) >> 8)-0x800000u;
        }

        // t = z*n^(-1) mod 256^H. Only the top digit of t differs.
        z[H-1] = (z[H-1]-k*z[0]) & 255u;
        carry = -((k*z[0]+z[H-1]) >> 8);
        for (int i = 0; i < H; ++i) {
            T next = i+1 < H ? z[i+1] : lanes<T>(0);
            T value = z[H+i]-k*next+carry;
            carry = (((value+128u) ^ 0x80000000u) >> 8)-0x800000u;
            x[i] = value-(carry << 8);
        }
    }

    template<class T> std::array<T,H> test(T k, T low, T top, int bits) const {
        std::array<T,H> x{};
        x[0] = low;
        x[H-1] = top;
        for (int j = bits-1; j >= 0; --j)
            step(x, k, lanes<T>(1)+(((k >> j)&1u) << 1));
        for (int j = 0; j < 8*(H-1)-1; ++j)
            step(x, k, lanes<T>(1));
        return x;
    }
};

template<int H> void run(const std::array<Word,4>& values, int repeats) {
    constexpr int m = 8*(H-1);
    const auto storage = std::make_unique<Plan<H>>();
    const auto& plan = *storage;
    std::array<Word,4> low, top;
    std::array<mpz_class,4> numbers, exponents, answer;
    mpz_class base = 3;
    mpz_class radix = mpz_class(1) << (m+8);
    int bits = 0;
    for (int j = 0; j < 4; ++j) {
        Word k = values[j];
        assert(k >= 7 && k <= 85 && k % 6 == 1);
        bits = std::max(bits, 32-__builtin_clz(k));
        numbers[j] = (mpz_class(k) << m)+1;
        exponents[j] = numbers[j] >> 1;
        low[j] = 0u-256/k;
        top[j] = 256%k;
    }

    std::array<Quad,H> joint;
    std::array<std::array<Word,H>,4> single;
    std::array<std::vector<double>,3> elapsed;
    for (int cycle = 0; cycle < repeats; ++cycle) {
        for (int i = 0; i < 3; ++i) {
            int method = (cycle+i)%3;
            clock_t start = clock();
            if (method == 0) {
                for (int j = 0; j < 4; ++j)
                    mpz_powm(answer[j].get_mpz_t(), base.get_mpz_t(), exponents[j].get_mpz_t(),
                             numbers[j].get_mpz_t());
            } else if (method == 1) {
                for (int j = 0; j < 4; ++j)
                    single[j] = plan.test(values[j], low[j], top[j], bits);
            } else {
                joint = plan.test(vld1q_u32(values.data()), vld1q_u32(low.data()),
                                  vld1q_u32(top.data()), bits);
            }
            elapsed[method].push_back(1000.0*(clock()-start)/CLOCKS_PER_SEC);
        }
        for (int j = 0; j < 4; ++j) {
            mpz_class x = 0;
            for (int i = H-1; i >= 0; --i) {
                int digit = int32_t(joint[i][j]);
                assert(digit >= -128 && digit < 128 && joint[i][j] == single[j][i]);
                x = (x << 8)+digit;
            }
            assert(abs(x) < numbers[j]);
            assert((answer[j]*radix-x)%numbers[j] == 0);
        }
    }
    std::array<double,3> times;
    for (int i = 0; i < 3; ++i) {
        std::sort(elapsed[i].begin(),elapsed[i].end());
        times[i] = elapsed[i][repeats/2];
    }
    std::printf("%d %u %d %.4f %.4f %.4f %.3f", m, values[0], repeats,
                times[0], times[1], times[2], times[1]/times[2]);
    for (int j = 0; j < 4; ++j)
        std::printf(" %d", int(answer[j]+1 == numbers[j]));
    std::puts("");
}

template<int H> void middle(const std::array<Word,4>& values, int rounds) {
    constexpr int m = 8*(H-1);
    const auto storage = std::make_unique<Plan<H>>();
    const auto& plan = *storage;
    std::array<mpz_class,4> numbers, input, encoded, output, folded;
    const mpz_class base = 3;
    const mpz_class radix = mpz_class(1) << (m+8);
    const mpz_class exponent = mpz_class(1) << rounds;
    const mpz_class bias = (radix-1)/255*128;
    std::array<std::array<Word,H>,4> single, start;
    std::array<Quad,H> joint, seed;
    for (int j = 0; j < 4; ++j) {
        Word k = values[j];
        numbers[j] = (mpz_class(k) << m)+1;
        mpz_powm_ui(input[j].get_mpz_t(), base.get_mpz_t(), k << 16, numbers[j].get_mpz_t());
        encoded[j] = input[j]*radix % numbers[j];
        mpz_class biased = encoded[j]+bias;
        std::array<uint8_t,H> bytes{};
        assert(0 <= biased && biased < radix);
        mpz_export(bytes.data(), nullptr, -1, 1, 0, 0, biased.get_mpz_t());
        for (int i = 0; i < H; ++i)
            seed[i][j] = start[j][i] = Word(bytes[i])-128;
    }
    mpz_class z, low, high_part;
    std::array<std::vector<double>,4> elapsed;
    for (int cycle = 0; cycle < 4; ++cycle) {
        for (int i = 0; i < 4; ++i) {
            int method = (cycle+i)%4;
            clock_t begin = clock();
            if (method == 0) {
                for (int j = 0; j < 4; ++j)
                    mpz_powm(output[j].get_mpz_t(), input[j].get_mpz_t(), exponent.get_mpz_t(),
                             numbers[j].get_mpz_t());
            } else if (method == 1) {
                single = start;
                for (int j = 0; j < 4; ++j)
                    for (int r = 0; r < rounds; ++r)
                        plan.step(single[j], values[j], Word(1));
            } else if (method == 2) {
                joint = seed;
                for (int r = 0; r < rounds; ++r)
                    plan.step(joint, vld1q_u32(values.data()), lanes<Quad>(1));
            } else {
                folded = encoded;
                for (int j = 0; j < 4; ++j)
                    for (int r = 0; r < rounds; ++r) {
                        z = folded[j]*folded[j];
                        mpz_fdiv_q_2exp(high_part.get_mpz_t(), z.get_mpz_t(), m);
                        mpz_fdiv_r_2exp(low.get_mpz_t(), z.get_mpz_t(), m);
                        mpz_submul_ui(high_part.get_mpz_t(), low.get_mpz_t(), values[j]);
                        Word last = mpz_fdiv_ui(high_part.get_mpz_t(), 256);
                        mpz_submul_ui(high_part.get_mpz_t(), numbers[j].get_mpz_t(), last);
                        mpz_fdiv_q_2exp(folded[j].get_mpz_t(), high_part.get_mpz_t(), 8);
                    }
            }
            elapsed[method].push_back(1000.0*(clock()-begin)/CLOCKS_PER_SEC);
        }
        for (int j = 0; j < 4; ++j) {
            std::array<uint8_t,H> bytes;
            for (int i = 0; i < H; ++i) {
                assert(joint[i][j] == single[j][i] && joint[i][j]+128 < 256);
                bytes[i] = uint8_t(joint[i][j]+128);
            }
            mpz_class x;
            mpz_import(x.get_mpz_t(), H, -1, 1, 0, 0, bytes.data());
            x -= bias;
            assert(abs(x) < numbers[j] && x == folded[j]);
            assert((output[j]*radix-x)%numbers[j] == 0);
        }
    }
    std::array<double,4> times;
    for (int i = 0; i < 4; ++i) {
        std::sort(elapsed[i].begin(),elapsed[i].end());
        times[i] = (elapsed[i][1]+elapsed[i][2])/2;
    }
    std::printf("middle %d %d %.4f %.4f %.4f %.4f %.3f\n", m, rounds,
                times[0], times[1], times[2], times[3], times[1]/times[2]);
}

int main() {
    const std::array<Word,4> small{7,13,19,25}, large{67,73,79,85};
    run<4>(large,9);
    run<16>(small,9);
    run<32>(large,9);
    run<64>(large,9);
    run<128>(large,5);
    run<256>(large,3);
    middle<1024>(large,64);
    middle<4096>(large,32);
    middle<16384>(large,16);
    middle<65536>(large,4);
}
