// Find both progressions from each of the two quadratic forms of discriminant -232.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using u32 = std::uint32_t;
using u64 = std::uint64_t;
using i64 = std::int64_t;
using Bytes = std::vector<std::uint8_t>;

constexpr u32 size = 1u << 26;
constexpr u32 first = 3073;
constexpr u32 last = first + 6*(size-1);
constexpr u32 low = size + (1u << 22);
constexpr u32 shift = 166096403;
constexpr u32 span = 1u << 20;

struct Stats {
    u32 primes = 0, split = 0, first_form = 0, second_form = 0;
    u32 raw = 0, live = 0, paired = 0;
};

static u32 root(u32 n) {
    return static_cast<u32>(std::sqrt(static_cast<double>(n)));
}

static u32 inverse(u32 a, u32 p) {
    i64 x = 1, y = 0;
    u32 b = p;
    while (b) {
        const u32 q = a/b;
        const u32 r = a-q*b;
        const i64 z = x-q*y;
        a = b;
        b = r;
        x = y;
        y = z;
    }
    if (a != 1) throw std::logic_error("nonunit");
    return static_cast<u32>(x < 0 ? x+p : x);
}

static u32 two_power(u32 p) {
    u64 result = 1;
    for (u32 bit = 1u << 27; bit; bit >>= 1) {
        result = result*result % p;
        if (shift & bit) {
            result += result;
            if (result >= p) result -= p;
        }
    }
    return static_cast<u32>(result);
}

static bool witness(u32 residue, u32 p, const Bytes& mask, Stats& stats) {
    // Every unit modulo six is its own inverse. Since p > size, there is
    // at most one admissible multiplier in this residue class.
    const u32 lift = ((7-residue%6)*(p%6))%6;
    const u64 s = residue+u64(lift)*p;
    if (s < first || s > last) return false;
    const u32 i = (s-first)/6;
    ++stats.raw;
    if (!(mask[i/8] & (1u << (i%8)))) return false;
    const std::array<u32,2> pair{p,i};
    std::cout.write(reinterpret_cast<const char*>(pair.data()), sizeof(pair));
    ++stats.live;
    return true;
}

static void visit(u32 a, u32 lo, u32 hi, Bytes& flags, const Bytes& mask, Stats& stats) {
    const u32 b = 58/a;
    for (u32 y = 1; b*y*y < hi; y += a) {
        const u32 base = b*y*y;
        u32 start = base < lo ? root((lo-base)/a)+1 : 1;
        if (a == 1) start |= 1;
        for (u32 x = start; a*x*x+base < hi; x += (a == 1 ? 2 : 1)) {
            const u32 p = a*x*x+base;
            auto& flag = flags[(p-lo)/2];
            if (flag == 0) continue;
            if (flag != 1) throw std::logic_error("duplicate or inert prime");
            flag = 2;
            if (a == 1) ++stats.first_form;
            else ++stats.second_form;
            // (a*x)^2 = -58*y^2 mod p. Thus 2^shift*s = ±y/(a*x).
            const u32 divisor = (u64(a)*x*two_power(p))%p;
            const u32 residue = u64(y)*inverse(divisor,p)%p;
            if ((u64(residue)*divisor)%p != y) throw std::logic_error("inverse failed");
            const bool left = witness(residue, p, mask, stats);
            const bool right = witness(p-residue, p, mask, stats);
            if (left && right) ++stats.paired;
        }
    }
}

int main(int argc, char** argv) {
    const bool prefix = argc == 2 && std::string(argv[1]) == "--prefix";
    const bool extension = argc == 2 && std::string(argv[1]) == "--extension";
    if (argc != 1 && !prefix && !extension) return 2;
    u32 begin = prefix ? last+1 : low;
    u32 high = prefix ? 2*last : last+1;
    if (extension) {
        begin = 2*last;
        high = begin + (1u << 23) + 2*size;
    }
    std::ios::sync_with_stdio(false);
    Bytes mask(size/8);
    if (!std::cin.read(reinterpret_cast<char*>(mask.data()), mask.size())) return 2;
    std::array<bool,29> squares{};
    for (u32 i = 1; i < 29; ++i) squares[i*i%29] = true;
    Bytes small(root(high)+1, 1);
    std::vector<u32> primes;
    for (u32 p = 3; p < small.size(); p += 2) {
        if (!small[p]) continue;
        primes.push_back(p);
        for (u32 j = p*p; j < small.size(); j += 2*p) small[j] = 0;
    }
    Stats stats;
    for (u32 lo = begin; lo < high; lo += span) {
        const u32 hi = std::min(lo+span, high);
        Bytes flags((hi-lo)/2, 1);
        for (u32 p : primes) {
            if (p*p >= hi) break;
            u32 first_multiple = (lo/p+1)*p;
            if (!(first_multiple&1)) first_multiple += p;
            for (u32 j = (first_multiple-lo)/2; j < flags.size(); j += p)
                flags[j] = 0;
        }
        for (u32 j = 0; j < flags.size(); ++j) {
            if (!flags[j]) continue;
            const u32 p = lo+2*j+1;
            ++stats.primes;
            const bool minus_two_square = p%8 == 1 || p%8 == 3;
            if (minus_two_square == squares[p%29]) ++stats.split;
            else flags[j] = 3;
        }
        visit(1,lo,hi,flags,mask,stats);
        visit(2,lo,hi,flags,mask,stats);
        if (std::find(flags.begin(), flags.end(), 1) != flags.end())
            throw std::logic_error("missing split prime");
    }
    std::cerr << stats.primes << " " << stats.split << " " << stats.first_form << " "
              << stats.second_form << " " << stats.raw << " " << stats.live << " "
              << stats.paired << "\n";
    return std::cout ? 0 : 1;
}
