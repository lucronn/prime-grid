// Independent single-progression census for Apple silicon.
#include <CommonCrypto/CommonDigest.h>
#include <arm_neon.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <vector>

using U = std::uint64_t;
using I = std::int64_t;
using Wide = __uint128_t;
using Pair = float64x2_t;
constexpr int depth = 22;
constexpr U panel = U(1) << depth;
constexpr U count = 5510000;
constexpr U origin = 631914000005;
constexpr U stride = 150;
constexpr U scale = U(1) << 40;
constexpr int chains = 8;
using Batch = std::array<Pair, chains>;

U product(U a, U b, U modulus) {
    return Wide(a) * b % modulus;
}

U power(U a, U exponent, U modulus) {
    U result = 1;
    for (; exponent; exponent >>= 1) {
        if (exponent & 1)
            result = product(result, a, modulus);
        a = product(a, a, modulus);
    }
    return result;
}

std::vector<U> progression(int bits) {
    const U bound = U(1) << bits;
    int root = int(std::sqrt(double(bound)));
    assert(U(root) * root <= bound && U(root + 1) * (root + 1) > bound);
    std::vector<bool> composite(root + 1);
    std::vector<bool> excluded(bound / (2 * panel));
    // Sieve the multiplier directly by solving 1 + 2L k = 0 modulo p.
    for (int p = 3; p <= root; p += 2) {
        if (composite[p])
            continue;
        if (p <= root / p)
            for (int n = p * p; n <= root; n += 2 * p)
                composite[n] = true;
        U first = p - power(2 * panel, p - 2, p);
        assert((1 + 2 * panel * first) % p == 0);
        for (U k = first; k < excluded.size(); k += p)
            excluded[k] = true;
    }
    std::vector<U> primes;
    for (U k = 1; k < excluded.size(); ++k)
        if (!excluded[k])
            primes.push_back(1 + 2 * panel * k);
    return primes;
}

// Store the canonical digits a + q*b of base^(2^rounds) modulo q^2.
std::array<U, 2> lift(Wide base, U q, int rounds) {
    U a = base % q;
    U b = base / q % q;
    for (int step = 0; step < rounds; ++step) {
        Wide square = Wide(a) * a;
        b = (square / q + Wide(2) * a * b) % q;
        a = square % q;
    }
    return {a, b};
}

void check_lift() {
    constexpr U q = 17;
    int hits = 0, squares = 0;
    for (U base = 0; base < q * q; ++base) {
        auto [a, b] = lift(base, q, 3);
        assert(a + q * b == power(base, 8, q * q));
        hits += a == q - 1;
        squares += a == q - 1 && b == q - 1;
    }
    assert(hits == 136 && squares == 8);
}

double centered(U value, U q) {
    return value > q / 2 ? double(I(value) - I(q)) : double(value);
}

struct Census {
    std::vector<std::uint16_t> last = std::vector<std::uint16_t>(count);
    std::vector<std::uint32_t> pending;
    int prime_number = 0;
    U hits = 0, squares = 0, probes = 0, probe_hits = 0;
    double scan_seconds = 0, lift_seconds = 0;

    void record(U index, U q) {
        assert(index < count && last[index] != prime_number);
        last[index] = prime_number;
        auto [a, b] = lift(Wide(origin + stride * index) * scale, q, depth);
        assert(a == q - 1);
        squares += b == q - 1;
        ++hits;
    }

    void controls(U q) {
        for (U block : {U(0), count / 2 - 16, count - 32}) {
            for (U index = block; index < block + 32; ++index) {
                U base = product(origin + stride * index, scale, q);
                bool hit = power(base, panel, q) == q - 1;
                assert(hit == (last[index] == prime_number));
                ++probes;
                probe_hits += hit;
            }
        }
    }

    __attribute__((noinline))
    void expand(const Batch &values, U q, U offset) {
        for (Pair pair : values) {
            for (int lane = 0; lane < 2; ++lane) {
                I value = I(pair[lane]);
                assert(double(value) == pair[lane] && std::abs(value) < I(q));
                U residue = value < 0 ? value + I(q) : value;
                for (U signed_value : {residue, q - residue}) {
                    U index = signed_value + q - offset;
                    if (index >= q)
                        index -= q;
                    if (index < count)
                        pending.push_back(index);
                }
            }
        }
    }

    void visit(U q) {
        ++prime_number;
        assert(q > count && prime_number <= 1264);
        U root = 1;
        for (U candidate = 2; power(root, panel, q) != q - 1; ++candidate)
            root = power(candidate, (q - 1) / (2 * panel), q);
        U offset = product(origin, power(stride, q - 2, q), q);
        U first = product(root, power(scale * stride, q - 2, q), q);
        U step = product(root, root, q);
        Batch values;
        for (Pair &pair : values) {
            for (int lane = 0; lane < 2; ++lane) {
                pair[lane] = centered(first, q);
                first = product(first, step, q);
            }
        }
        const Batch start = values;
        constexpr int width = 2 * chains;
        const double jump = centered(power(step, width, q), q);
        const Pair multiplier = vdupq_n_f64(jump);
        const Pair slope = vdupq_n_f64(jump / q);
        const Pair modulus = vdupq_n_f64(q);
        const double radius = (count - 1) / 2.0;
        double middle = offset + radius;
        if (2 * middle > q)
            middle -= q;
        const Pair target = vdupq_n_f64(std::abs(middle));

        static_assert(panel % (2 * width) == 0);
        pending.clear();
        std::clock_t before = std::clock();
        for (U group = 0; group < panel / (2 * width); ++group) {
            Pair nearest = modulus;
            #pragma clang loop unroll(full)
            for (int i = 0; i < chains; ++i) {
                Pair magnitude = vabsq_f64(values[i]);
                Pair folded = vminq_f64(magnitude, vsubq_f64(modulus, magnitude));
                nearest = vminq_f64(nearest, vabdq_f64(folded, target));
            }
            if (vminvq_f64(nearest) <= radius)
                expand(values, q, offset);
            #pragma clang loop unroll(full)
            for (int i = 0; i < chains; ++i) {
                Pair x = values[i];
                Pair quotient = vrndnq_f64(vmulq_f64(x, slope));
                Pair high = vmulq_f64(x, multiplier);
                Pair error = vfmsq_f64(high, x, multiplier);
                values[i] = vsubq_f64(vfmsq_f64(high, quotient, modulus), error);
            }
        }
        scan_seconds += double(std::clock() - before) / CLOCKS_PER_SEC;
        before = std::clock();
        for (U index : pending)
            record(index, q);
        lift_seconds += double(std::clock() - before) / CLOCKS_PER_SEC;
        for (int i = 0; i < chains; ++i)
            for (int lane = 0; lane < 2; ++lane) {
                double total = values[i][lane] + start[i][lane];
                assert(total == 0 || std::abs(total) == q);
            }
        controls(q);
    }

    void report(int bits) const {
        std::vector<std::uint8_t> live(count);
        U survivors = 0, end = count;
        for (U i = 0; i < count; ++i) {
            live[i] = last[i] == 0;
            if (live[i] && ++survivors == panel)
                end = i;
        }
        unsigned char digest[CC_SHA256_DIGEST_LENGTH];
        CC_SHA256(live.data(), CC_LONG(count), digest);
        std::printf("bits %d primes %d hits %llu squares %llu first %llu live %llu "
                    "last_index %llu probes %llu probe_hits %llu scan_cpu %.6f lift_cpu %.6f\n",
                    bits, prime_number, hits, squares, count - survivors, survivors,
                    end, probes, probe_hits, scan_seconds, lift_seconds);
        for (unsigned char byte : digest)
            std::printf("%02x", byte);
        std::printf("\n");
        std::fflush(stdout);
        assert(squares == 0 && survivors >= panel);
    }
};

int main(int argc, char **argv) {
    assert(argc == 2 && std::fegetround() == FE_TONEAREST);
    int limit = std::atoi(argv[1]);
    assert(limit == 32 || limit == 37);
    check_lift();
    auto primes = progression(limit);
    assert(primes.size() == (limit == 32 ? 44 : 1264));
    Census census;
    auto next = primes.begin();
    for (int bits : {32, 36, 37}) {
        while (next != primes.end() && *next < (U(1) << bits)) {
            census.visit(*next++);
            if (std::clock() > 10 * CLOCKS_PER_SEC) {
                std::fprintf(stderr, "CPU budget reached after %d primes\n", census.prime_number);
                return 2;
            }
        }
        census.report(bits);
        if (bits == limit)
            break;
    }
    assert(next == primes.end());
}
