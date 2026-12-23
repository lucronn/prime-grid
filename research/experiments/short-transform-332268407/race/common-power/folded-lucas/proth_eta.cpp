// Screen the coefficients selected by repeated extraction of index 4i+2.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

using u32 = std::uint32_t;
using u64 = std::uint64_t;

#ifdef DOUBLE_GRID
// The odd indices in this grid reproduce the original progression.
constexpr u32 exponent = 332192806;
constexpr u32 count = 1u << 27;
constexpr u32 offset = 1;
#else
constexpr u32 exponent = 332192807;
constexpr u32 count = 1u << 26;
constexpr u32 offset = 2;
#endif
constexpr u32 limit = 1u << 28;

// Return 2^(-exponent) mod p using modular halving after a square.
static u32 inverse_power(u32 p) {
    u64 a = 1;
    for (u32 bit = 1u << 28; bit; bit >>= 1) {
        a = a*a % p;
        if (exponent & bit) a = (a + (a & 1)*p)/2;
    }
    return u32(a);
}

static u32 positive_power(u32 p) {
    u64 result = 1;
    u64 power = 2;
    for (u32 e = exponent; e; e >>= 1) {
        if (e & 1) result = result*power % p;
        power = power*power % p;
    }
    return u32(result);
}

using Mask = std::vector<std::uint8_t>;
using Wide = unsigned __int128;

// The two base-p digits of 2^(-exponent) keep the square lift in 64 bits.
// Adapted from lifted_root in ../pair-sum/sieve.cpp.
static u64 square_root_position(u64 p) {
    u64 modulus = p*p;
    u64 value = 1;
    for (u32 bit = 1u << 28; bit; bit >>= 1) {
        const u64 hi = value / p;
        const u64 lo = value % p;
        const u64 square = lo*lo;
        value = ((square/p + 2*hi*lo) % p)*p + square%p;
        if (exponent & bit) value = (value + (value & 1)*modulus)/2;
    }
    u64 residue = (2*modulus-offset-value) % modulus;
    while (residue % 3) residue += modulus;
    return residue/3;
}

static Wide square_mod(Wide value, Wide modulus) {
    if (modulus <= UINT64_MAX) return value*value % modulus;
    Wide result = 0;
    for (Wide k = value; k; k >>= 1) {
        if (k & 1) {
            result += value;
            if (result >= modulus) result -= modulus;
        }
        value *= 2;
        if (value >= modulus) value -= modulus;
    }
    return result;
}

static Wide direct_position(Wide modulus) {
    Wide value = 1;
    for (u32 bit = 1u << 28; bit; bit >>= 1) {
        value = square_mod(value, modulus);
        if (exponent & bit) value = (value + (value & 1)*modulus)/2;
    }
    Wide residue = (2*modulus-offset-value) % modulus;
    while (residue % 3) residue += modulus;
    return residue/3;
}

struct Witness {
    u32 prime;
    std::vector<int> symbol;
    std::vector<int> candidate;

    explicit Witness(u32 p) : prime(p), symbol(p, -1), candidate(p) {
        symbol[0] = 0;
        for (u32 x = 1; x < p; ++x) symbol[x*x % p] = 1;
        const u32 power = positive_power(p);
        for (u32 i = 0; i < p; ++i)
            candidate[i] = symbol[(1+power*(offset+3*i)) % p];
    }

    bool excludes(u32 t, u32 p) const {
        return candidate[t%prime]*symbol[p%prime] == -1;
    }
};

// A parity hit with an odd p-adic valuation requires p*n_t to be square.
// Most labels fit in two bytes. A structured label can have billions of
// divisors, so hand its remaining exact multipliers to the Python replay.
struct DivisorCounts {
    std::vector<std::uint16_t> counts;
    std::map<u32, std::vector<u32>> overflow;

    explicit DivisorCounts(bool enabled) : counts(enabled ? count : 0, 1) {}

    void multiply(u32 t, u32 prime, u32 order) {
        const u32 next = counts[t]*(order+1);
        if (next && next <= UINT16_MAX) {
            counts[t] = next;
            return;
        }
        auto& factors = overflow[t];
        if (counts[t]) factors.push_back(counts[t]);
        counts[t] = 0;
        factors.push_back(prime);
        factors.push_back(order);
    }

    void report(const Mask& possible, const Mask& mask) const {
        u64 pairs = 0;
        for (u32 t = 0; t < count; ++t) {
            const u32 ways = counts[t];
            if (!ways) continue;
            if ((ways & 1) != ((possible[t/8] >> (t%8)) & 1))
                throw std::runtime_error("divisor parity disagrees with square sieve");
            if ((ways == 1) != bool((mask[t/8] >> (t%8)) & 1))
                throw std::runtime_error("unit divisor count disagrees with trial sieve");
            pairs += ways;
        }
        std::cerr << pairs << ' ' << overflow.size() << '\n';
        for (const auto& [t, factors] : overflow) {
            std::cerr << t;
            for (u32 value : factors) std::cerr << ' ' << value;
            std::cerr << '\n';
        }
    }
};

static u32 screen_powers(u64 p, u32 start, const std::vector<Witness>& witnesses,
                         Mask& possible, DivisorCounts& divisors) {
    const u64 square = p*p;
    const u64 lift = square_root_position(p);
    if (lift % p != start || ((lift < count || p < 65536) && lift != direct_position(square)))
        throw std::runtime_error("inconsistent trial lift");
    std::vector<std::pair<Wide, Wide>> powers;
    Wide modulus = square;
    Wide root = lift;
    while (root < count) {
        if (modulus > (Wide(1) << 125)/p)
            throw std::runtime_error("higher power needs wider arithmetic");
        modulus *= p;
        const Wide next = direct_position(modulus);
        if (next % (modulus/p) != root) throw std::runtime_error("inconsistent higher lift");
        powers.emplace_back(modulus, next);
        root = next;
    }
    for (u32 t = start; t < count; t += p) {
        const auto bit = 1u << (t%8);
        if (divisors.counts.empty() && !(possible[t/8] & bit)) continue;
        u32 order = 1;
        if (t % square == lift) {
            ++order;
            for (const auto& [power, position] : powers) {
                if (t % power != position) break;
                ++order;
            }
        }
        if (!divisors.counts.empty()) divisors.multiply(t, u32(p), order);
        if (order % 2 == 0 || !(possible[t/8] & bit)) continue;
        if (p % 24 == 17 && order % 4 == 1) {
            bool excluded = false;
            for (const auto& test : witnesses) {
                if (test.excludes(t, p)) {
                    excluded = true;
                    break;
                }
            }
            if (!excluded) throw std::runtime_error("missing nonsquare witness");
        }
        possible[t/8] &= ~bit;
    }
    // For each prime bound the largest even exponent appearing anywhere.
    const u32 even_order = (1+powers.size())/2*2;
    return even_order*(32-__builtin_clz(u32(p)));
}

static u32 trial_position(u32 p) {
    // offset+3t = -2^(-exponent) mod p. Lift to a multiple of three.
    // The lifted residue can approach 3*p for 31-bit moduli.
    u64 residue = (2*p-offset-inverse_power(p)) % p;
    while (residue % 3) residue += p;
    return residue/3;
}

// Count every small side of a factor pair, including the endpoint 1.
// The congruence for trial_position also works for composite a coprime to 6.
static void pair_prefix() {
    Mask parity(count/8, 255);
    u64 hits = count;
    for (u32 a = 5; a < 3*count; a += 2) {
        if (a % 3 == 0) continue;
        const u32 start = trial_position(a);
        const u64 power = positive_power(a);
        if (start >= a || (power*(offset+3*start)+1) % a)
            throw std::runtime_error("factor-pair root failed positive powering");
        for (u32 t = start; t < count; t += a) {
            parity[t/8] ^= 1u << (t%8);
            ++hits;
        }
    }
    std::cerr << hits << '\n';
    std::cout.write(reinterpret_cast<const char*>(parity.data()), parity.size());
    if (!std::cout) throw std::runtime_error("could not write pair parities");
}

// Above the label range, each prime hits at most one label. Keep every
// witness for a label, including when another factor already excluded it.
static void extend(const std::vector<bool>& base, u32 lower, u32 upper) {
    Mask selected(count/8);
    if (!std::cin.read(reinterpret_cast<char*>(selected.data()), selected.size()))
        throw std::runtime_error("expected an input mask");
    constexpr u32 span = 1u << 18;
    std::vector<u32> records;
    u64 prime_sum = 0;
    u32 primes = 0;
    for (u32 low = lower; low < upper; low += span) {
        Mask composite(span/2);
        for (u32 p = 3; p*p < low+span; p += 2) {
            if (base[p/2]) continue;
            u32 start = (low/p+1)*p;
            if (start < p*p) start = p*p;
            if (start % 2 == 0) start += p;
            for (u32 j = (start-low)/2; j < span/2; j += p)
                composite[j] = 1;
        }
        for (u32 j = 0; j < span/2; ++j) {
            if (composite[j]) continue;
            const u32 p = low+2*j+1;
            ++primes;
            prime_sum += p;
            const u32 t = trial_position(p);
            if (t < count && (selected[t/8] & (1u << (t%8)))) {
                records.push_back(t);
                records.push_back(p);
            }
        }
    }
    std::cerr << primes << ' ' << prime_sum << '\n';
    std::cout.write(reinterpret_cast<const char*>(records.data()), records.size()*sizeof(u32));
    if (!std::cout) throw std::runtime_error("could not write divisor records");
}

int main(int argc, char** argv) try {
    if (argc == 2 && std::string(argv[1]) == "--pair-prefix") {
        pair_prefix();
        return 0;
    }
    const bool smooth = argc == 2 && std::string(argv[1]) == "--smooth-pairs";
    const bool audit = smooth || (argc == 2 && std::string(argv[1]) == "--powers");
    const bool extra = argc == 2 && std::string(argv[1]) == "--extend";
    const bool band31 = argc == 2 && std::string(argv[1]) == "--band31";
    const bool wide = argc == 2 && std::string(argv[1]) == "--wide";
    if (argc > 1 && !audit && !extra && !band31 && !wide)
        throw std::runtime_error("usage: proth_eta [--powers|--smooth-pairs|--extend|--band31|--pair-prefix|--wide]");
    const u32 bound = (extra || band31) ? 1u << 16 : limit;
    std::vector<bool> composite(bound/2);
    for (u32 p = 3; p*p < bound; p += 2) {
        if (composite[p/2]) continue;
        for (u32 j = p*p/2; j < bound/2; j += p)
            composite[j] = true;
    }
    if (extra || band31) {
        if (band31)
            extend(composite, 1u << 30, 1u << 31);
        else
            extend(composite, limit, 1u << 30);
        return 0;
    }

    const u32 positions = wide ? 4*count : count;
    Mask mask(positions/8, 255);
    Mask possible;
    DivisorCounts divisors(smooth);
    std::vector<Witness> witnesses;
    u64 lost_bits = 0;
    if (audit) {
        possible = mask;
        for (u32 p = 5; p <= 313; p += 2)
            if (!composite[p/2]) witnesses.emplace_back(p);
    }
    u32 primes = 2;
    u64 prime_sum = 5;
    u64 incidences = 0;
    for (u32 p = 5; p < limit; p += 2) {
        if (composite[p/2]) continue;
        ++primes;
        prime_sum += p;
        const u32 start = trial_position(p);
        const u64 coefficient = positive_power(p);
        if (start >= p || (coefficient*(offset+3*start)+1) % p)
            throw std::runtime_error("trial root failed independent powering");
        if (audit && start < count)
            lost_bits += screen_powers(p, start, witnesses, possible, divisors);
        for (u32 t = start; t < positions; t += p) {
            mask[t/8] &= ~(1u << (t%8));
            ++incidences;
        }
    }
    std::cerr << primes << ' ' << prime_sum << ' ' << incidences << '\n';
    std::cout.write(reinterpret_cast<const char*>(mask.data()), mask.size());
    if (audit) {
        std::cerr << lost_bits << '\n';
        std::cout.write(reinterpret_cast<const char*>(possible.data()), possible.size());
    }
    if (smooth) divisors.report(possible, mask);
    if (!std::cout) throw std::runtime_error("could not write survivor mask");
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
