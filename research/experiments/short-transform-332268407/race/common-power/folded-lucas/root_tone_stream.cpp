#include <gmpxx.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <iostream>
#include <stdexcept>
#include <vector>

using Big = mpz_class;
using Word = mp_limb_t;
using Clock = std::chrono::steady_clock;
static_assert(GMP_NUMB_BITS == 64 && sizeof(unsigned long) == 8);

static void require(bool ok) {
    if (!ok) throw std::runtime_error("harmonic projection failed");
}

static Word checksum(const Big& x) {
    Word result = 0;
    for (size_t i = 0; i < mpz_size(x.get_mpz_t()); ++i)
        result ^= mpz_getlimbn(x.get_mpz_t(), i);
    return result;
}

struct Projection {
    Word weight, quotient;
    Word carry = 0, folded = 0;
};

static std::vector<Projection> stream(const Big& z, const Big& n, Word k, unsigned m,
                                      unsigned probes, unsigned& fallbacks) {
    require(m >= 128 && probes <= 4096 && 0 <= z && z < n);
    Big head = z >> (m-48);
    Big base = Big(k) << 48;
    std::vector<Projection> states;
    for (Word j = 1; j <= probes; ++j) {
        Word w = j*j;
        Big q = (head*w)/base;
        if (q != ((head+1)*w)/(base-1)) {
            ++fallbacks;
            q = z*w/n;
        }
        states.push_back({w, q.get_ui(), q.get_ui(), 0});
    }

    // j² z - q n = j² z + q - q k 2^m. Stream the complete low limbs once.
    constexpr size_t tile = 512;
    std::array<Word, tile> output;
    size_t bulk = m/64;
    size_t used = std::min(bulk, mpz_size(z.get_mpz_t()));
    const Word* input = mpz_limbs_read(z.get_mpz_t());
    for (size_t pos = 0; pos < used; pos += tile) {
        size_t length = std::min(tile, used-pos);
        for (auto& item : states) {
            Word high = mpn_mul_1(output.data(), input+pos, length, item.weight);
            item.carry = high + mpn_add_1(output.data(), output.data(), length, item.carry);
            Word combined = 0;
            for (size_t i = 0; i < length; ++i) combined ^= output[i];
            item.folded ^= combined;
        }
    }
    Big top = z >> (64*bulk);
    for (auto& item : states) {
        if (used < bulk) {
            item.folded ^= item.carry;
            item.carry = 0;
        }
        Big tail = top*item.weight+item.carry-((Big(k)*item.quotient) << (m%64));
        require(tail >= 0);
        item.folded ^= checksum(tail);
    }
    return states;
}

static void verify(const Projection& item, const Big& z, const Big& n) {
    Big value = z*item.weight;
    Big q = value/n;
    Big residue = value-q*n;
    require(item.quotient == q && item.folded == checksum(residue));
    require(__builtin_parityl(item.folded) == int(mpz_popcount(residue.get_mpz_t()) % 2));
}

static void controls() {
    unsigned checks = 0, fallbacks = 0;
    for (unsigned m : {192, 232, 255, 32776}) {
        for (Word k : {1073741843ul, 2147483647ul}) {
            Big n = (Big(k) << m)-1;
            std::vector<Big> tests{0, 1, n-1, n/4, n/4+1, n/225, n/225+1,
                                   (Big(1) << (m-65))-1};
            for (const Big& z : tests) {
                for (const auto& item : stream(z, n, k, m, 128, fallbacks)) {
                    verify(item, z, n);
                    ++checks;
                }
            }
        }
    }
    require(fallbacks > 0);
    std::cout << "checks " << checks << " fallbacks " << fallbacks << "\n";
}

int main(int argc, char** argv) {
    controls();
    if (argc == 1) return 0;
    require(argc == 2 && std::string(argv[1]) == "--sample");
    constexpr Word k = 1073741843;
    constexpr unsigned m = 332192808, probes = 128;
    Big n = (Big(k) << m)-1;
    gmp_randclass gen(gmp_randinit_mt);
    gen.seed(906707ul);
    Big t = gen.get_z_range(n);
    Big z = t*t;
    Big high = z >> m;
    mpz_fdiv_r_2exp(z.get_mpz_t(), z.get_mpz_t(), m);
    Word rem = mpz_tdiv_q_ui(high.get_mpz_t(), high.get_mpz_t(), k);
    z += high+(Big(rem) << m);
    if (z >= n) z -= n;
    unsigned fallbacks = 0;
    auto start = Clock::now();
    auto results = stream(z, n, k, m, probes, fallbacks);
    double elapsed = std::chrono::duration<double>(Clock::now()-start).count();
    for (unsigned j : {1, 31, 73, 128}) verify(results[j-1], z, n);
    Word digest = 0;
    for (const auto& item : results) {
        digest ^= item.folded;
        std::cout << __builtin_parityl(item.folded);
    }
    std::cout << "\n" << k << " " << m << " " << probes << " "
              << fallbacks << " " << digest << " " << elapsed << "\n";
}
