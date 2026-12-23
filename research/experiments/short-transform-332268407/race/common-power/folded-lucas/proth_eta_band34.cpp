// Transpose the first harmonic screen across the whole Proth progression.
// Input: a low-bit-first mask. Output: one packed word for each prime hit.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using u32 = std::uint32_t;
using u64 = std::uint64_t;
using i64 = std::int64_t;
using Wide = unsigned __int128;
using SignedWide = __int128;

constexpr u64 exponent = 332192807;
constexpr unsigned lanes = 8;
constexpr u32 span = 1 << 21;
constexpr u32 wheel = 3*5*7*11*13;
using Mask = std::vector<std::uint8_t>;
using Group = std::array<u64, lanes>;

static u64 inverse_word(u64 p) {
    // Five low bits of the inverse, then lift to 10, 20, 40 and 80 bits.
    u64 x = (3*p)^2;
    for (int i = 0; i < 4; ++i) x *= 2-p*x;
    return x;
}

static Group multipliers(const Group& primes) {
    // Each lane stores v = -2^s mod p. A subtractive Montgomery square
    // maps s to 2s-64. A doubling supplies the next exponent bit.
    constexpr unsigned steps = 22;
    constexpr u64 adjust = (u64{80} << steps)-64-exponent;
    static_assert(adjust < (1u << steps));
    std::array<i64, lanes> v;
    Group inverse;
    for (unsigned i = 0; i < lanes; ++i) {
        inverse[i] = inverse_word(primes[i]);
        v[i] = (primes[i]*(inverse[i] & 65535)) >> 16;
    }
    for (int bit = steps-1; bit >= 0; --bit) {
        i64 scale = 1 + ((adjust >> bit) & 1);
        for (unsigned i = 0; i < lanes; ++i) {
            Wide square = SignedWide(v[i])*v[i];
            u64 correction = u64(square)*inverse[i];
            i64 top = (Wide(correction)*primes[i]) >> 64;
            v[i] = scale*(top-i64(square >> 64));
        }
    }
    Group h;
    for (unsigned i = 0; i < lanes; ++i) {
        i64 p = primes[i];
        i64 x = v[i];
        if (x < 0) x += p;
        if (x >= p) x -= p;
        h[i] = x;
    }
    return h;
}

template<unsigned label_bits, bool riesel = false>
static void collect(const Group& primes, unsigned used, const Mask& selected,
                    std::vector<u64>& hits) {
    constexpr u64 labels = u64{1} << label_bits;
    constexpr u64 offset = label_bits == 27 ? 1 : 2;
    auto h = multipliers(primes);
    for (unsigned i = 0; i < used; ++i) {
        if constexpr (riesel) {
            // h = -2^-exponent mod p. Reflect the Proth progression to
            // h + 2K + 12i = lift*p. Every prime here is its own inverse mod 12.
            static_assert(label_bits == 27);
            constexpr u64 twice_first = 2*((u64{1} << 30)+1);
            const u64 shift = h[i] + twice_first;
            const u64 p = primes[i];
            const u64 lift = (shift % 12)*(p % 12) % 12;
            if (lift*p < shift) continue;
            const u64 index = (lift*p-shift)/12;
            if (index < labels && ((selected[index/8] >> (index%8)) & 1))
                hits.push_back((p << label_bits) | index);
            continue;
        } else if constexpr (label_bits == 27) {
            // Interleave both diagonals. For N = 1 + 2^(m-1)(3u+1),
            // the multiplier 3u+1 must be twice the old root modulo p.
            u64 p = primes[i];
            u64 k = 2*h[i];
            if (k >= p) k -= p;
            if (k >= 3*labels) continue;
            // At most one lift can fit, since 2p > 3*labels.
            h[i] = k % 3 == offset ? k : k+p;
        } else if constexpr (label_bits == 28) {
            // Here p > labels but k = 2+3t may exceed p. Choose the unique
            // lift congruent to 2 mod 3 using p inverse = p mod 3.
            u64 lift = ((2 - h[i]%3) * (primes[i]%3)) % 3;
            h[i] += lift * primes[i];
        }
        if (h[i] >= 3*labels || h[i] % 3 != offset) continue;
        u64 t = h[i]/3;
        if ((selected[t/8] >> (t%8)) & 1) hits.push_back((primes[i] << label_bits) | t);
    }
}

static std::vector<u32> base_primes() {
    constexpr u32 stop = 1u << 17;
    std::vector<bool> composite(stop);
    std::vector<u32> primes;
    for (u32 p = 3; p < stop; p += 2) {
        if (composite[p]) continue;
        if (p > 13) primes.push_back(p);
        if (p < 363) {
            for (u32 x = p*p; x < stop; x += 2*p) composite[x] = true;
        }
    }
    return primes;
}

template<unsigned label_bits, bool riesel = false>
static void search(u64 lower, u64 upper) {
    constexpr u64 labels = u64{1} << label_bits;
    Mask selected(labels/8);
    if (!std::cin.read(reinterpret_cast<char*>(selected.data()), selected.size()))
        throw std::runtime_error("missing input mask");
    auto base = base_primes();
    std::vector<u64> hits;
    Group pending{};
    unsigned used = 0;
    std::vector<u64> words(span/128);
    // One period of word masks for the five smallest odd primes.
    std::vector<u64> pattern(wheel, ~u64{0});
    for (u32 p : {3, 5, 7, 11, 13})
        for (u32 j = p/2; j < wheel*64; j += p)
            pattern[j/64] &= ~(u64{1} << (j%64));
    u64 sum = 0;
    u64 count = 0;
    for (u64 low = lower; low < upper; low += span) {
        u32 offset = (low/128) % wheel;
        for (auto& word : words) {
            word = pattern[offset];
            if (++offset == wheel) offset = 0;
        }
        for (u64 p : base) {
            if (p*p >= low+span) break;
            u64 first = std::max(p*p, (low/p+1)*p);
            if (!(first & 1)) first += p;
            for (u32 j = (first-low)/2; j < span/2; j += p)
                words[j/64] &= ~(u64{1} << (j%64));
        }
        for (u32 i = 0; i < words.size(); ++i) {
            u64 word = words[i];
            while (word) {
                u64 p = low+128*i+2*__builtin_ctzll(word)+1;
                word &= word-1;
                ++count;
                sum += p;
                pending[used++] = p;
                if (used == lanes) {
                    collect<label_bits, riesel>(pending, used, selected, hits);
                    used = 0;
                }
            }
        }
    }
    if (used) {
        std::fill(pending.begin()+used, pending.end(), pending[0]);
        collect<label_bits, riesel>(pending, used, selected, hits);
    }
    std::cerr << count << ' ' << sum << '\n';
    std::cout.write(reinterpret_cast<const char*>(hits.data()), hits.size()*sizeof(u64));
    if (!std::cout) throw std::runtime_error("could not write hits");
}

// Process a sorted stream from the viewer's row sieve, including partial rows.
static void grid_primes() {
    Mask selected(1u << 23);
    if (!std::cin.read(reinterpret_cast<char*>(selected.data()), selected.size()))
        throw std::runtime_error("missing 26-bit label mask");
    std::vector<u64> hits;
    Group primes;
    u64 previous = u64{1} << 34;
    while (true) {
        std::cin.read(reinterpret_cast<char*>(primes.data()), sizeof primes);
        const auto bytes = std::cin.gcount();
        if (bytes % sizeof(u64) || (!std::cin && !std::cin.eof()))
            throw std::runtime_error("incomplete grid data");
        if (!bytes) break;
        const unsigned used = bytes / sizeof(u64);
        for (unsigned i = 0; i < used; ++i) {
            if (primes[i] <= previous || !(primes[i] & 1) || primes[i] >= (u64{1} << 35))
                throw std::runtime_error("invalid grid divisor");
            previous = primes[i];
        }
        std::fill(primes.begin()+used, primes.end(), previous);
        collect<26>(primes, used, selected, hits);
    }
    std::cout.write(reinterpret_cast<const char*>(hits.data()), hits.size()*sizeof(u64));
    if (!std::cout) throw std::runtime_error("could not write grid hits");
}

int main(int argc, char** argv) try {
    if (argc == 2 && std::string(argv[1]) == "--grid") {
        grid_primes();
        return 0;
    }
    if (argc == 2 && std::string(argv[1]) == "--double") {
        search<27>(u64{1} << 28, u64{1} << 34);
        return 0;
    }
    if (argc == 2 && std::string(argv[1]) == "--wide") {
        search<28>(u64{1} << 28, u64{1} << 30);
        return 0;
    }
    if (argc == 2 && std::string(argv[1]) == "--wide-31") {
        search<28>(u64{1} << 30, u64{1} << 31);
        return 0;
    }
    if (argc == 2 && std::string(argv[1]) == "--riesel-31") {
        search<27, true>(u64{1} << 30, u64{1} << 31);
        return 0;
    }
    if (argc != 3) throw std::runtime_error("expected lower and upper powers of two");
    unsigned a = std::stoul(argv[1]);
    unsigned b = std::stoul(argv[2]);
    if (a < 30 || a >= b || b > 34) throw std::runtime_error("need 30 <= a < b <= 34");
    search<26>(u64{1} << a, u64{1} << b);
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
