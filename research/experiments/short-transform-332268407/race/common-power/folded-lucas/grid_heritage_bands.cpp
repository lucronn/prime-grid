// The Python launcher copies the declarations and kernels before main from
// grid_heritage_supply.cpp so the comparison runs the same original sieve.
#include "supply_kernels.hpp"

#include <algorithm>
#include <cstdlib>
#include <utility>

#ifdef NDEBUG
#error Build this comparison with assertions enabled.
#endif

constexpr Word end_limit = 2 * limit;
constexpr Word half = limit / 2;
using Pair = std::pair<Word, Word>;
using Mask = std::vector<bool>;

double cpu() {
    return static_cast<double>(std::clock()) / CLOCKS_PER_SEC;
}

struct Nonsquare {
    static constexpr Word bases[] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53};
    bool square[54][54] = {};
    Word fallback = 0;

    Nonsquare() {
        for (Word b : bases) {
            for (Word j = 0; j < b; ++j) square[b][j*j % b] = true;
        }
    }

    Word operator()(Word p) {
        // Reciprocity has positive sign because p = 1 mod 8.
        for (Word b : bases) {
            if (!square[b][p % b]) return b;
        }
        ++fallback;
        for (Word b = 55; b < p; b += 2) {
            if (power(b, (p-1)/2, p) == p-1) return b;
        }
        std::abort();
    }
};

Wide coefficient(Word p) {
    // Keep seven prefixes of h. Each prefix supplies one binary power for s.
    static_assert(h >> 14 == 27);
    static_assert(s == 180*h + (h>>3) + (h>>4) + (h>>5) + (h>>9)
                      + (h>>12) + (h>>13) + 28);
    Wide prefix[15];
    prefix[14] = 1u << 27;
    for (int i = 13; i >= 0; --i)
        prefix[i] = ((prefix[i+1]*prefix[i+1]) << ((h>>i)&1)) % p;
    const Wide x = prefix[0];
    const Wide x2 = x*x % p;
    const Wide x5 = x2*x2 % p * x % p;
    Wide y = x5;
    for (int i = 0; i < 3; ++i) y = y*y % p;
    y = y*x5 % p; // 45h
    y = y*y % p;
    y = y*y % p;
    Wide tail = (prefix[13] << 28) % p;
    for (int i : {12, 9, 5, 4, 3}) tail = tail*prefix[i] % p;
    return x*((y*tail % p) + p - 1) % p;
}

Wide inverse(Word a, Word p) {
    std::int64_t t = 0, next_t = 1;
    Word r = p, next_r = a;
    while (next_r) {
        const Word q = r/next_r;
        const Word remain = r - q*next_r;
        const auto update = t - q*next_t;
        t = next_t;
        next_t = update;
        r = next_r;
        next_r = remain;
    }
    assert(r == 1);
    return t < 0 ? t + p : t;
}

Wide tiny_power(Word b, Word k, Word p) {
    // k has exactly 25 bits. (p-1)^2 * b fits for b < 256.
    if (b >= 256) return power(b, k, p);
    Wide y = b;
    for (int i = 23; i >= 0; --i)
        y = y*y*((k>>i)&1 ? b : 1) % p;
    return y;
}

enum Method { Separate, Combined, Euclid };

template<Method method>
Pair roots(Word p, Word b) {
    const Wide a = coefficient(p);
    const Word k = (p-1)/8;
    Wide u, r;
    if constexpr (method == Combined) {
        const Wide a2 = a*a % p;
        const Wide a4 = a2*a2 % p;
        const Wide a7b = a4*a2 % p * a % p * b % p;
        r = power(a7b*a % p, k-1, p)*a7b % p;
        u = a*r % p;
    } else {
        u = tiny_power(b, k, p);
        if constexpr (method == Separate) r = u*power(a, p-2, p) % p;
        else r = u*inverse(a, p) % p;
    }
    // Each +/- pair has a unique odd representative between 1 and p-1.
    const Wide z = (u*u % p)*r % p;
    const Word first = (r&1) ? r : p-r;
    const Word second = (z&1) ? z : p-z;
    return std::minmax(first, second);
}

bool eligible(Word v) {
    return v < limit && v%3 != 0;
}

template<Method method>
Mask extend(const char* name, const std::vector<Word>& primes, const Mask& live,
            std::vector<Pair>& saved) {
    const double start = cpu();
    Nonsquare choose;
    Mask result = live;
    for (std::size_t i = 0; i < primes.size(); ++i) {
        const Word p = primes[i];
        const Pair pair = roots<method>(p, choose(p));
        saved[i] = pair;
        for (Word v : {pair.first, pair.second}) {
            if (eligible(v)) result[v/2] = false;
        }
    }
    std::printf("%s %.6f fallback %u\n", name, cpu()-start, choose.fallback);
    return result;
}

void audit(const std::vector<Word>& primes, const Mask& live, const Mask& after,
           const std::vector<Pair>& saved, const char* path) {
    const double start = cpu();
    std::FILE* file = path ? std::fopen(path, "wx") : nullptr;
    if (path && !file) {
        std::perror(path);
        std::exit(1);
    }
    if (file) std::fputs("q,v1,v2,live1,live2\n", file);
    Word raw[3] = {}, survivors[3] = {}, paired[3] = {};
    Word multiple = 0;
    Mask observed(half, false);
    for (std::size_t i = 0; i < primes.size(); ++i) {
        const Word p = primes[i];
        const Wide a = (power(2, s+h, p) + p - power(2, h, p)) % p;
        const auto [v, w] = saved[i];
        assert(v < w && w < p && (v&1) && (w&1));
        assert((Wide(v)*v + Wide(w)*w) % p == 0);
        int count = 0, hits = 0;
        for (Word x : {v, w}) {
            assert(power(a*x % p, 4, p) == p-1);
            if (!eligible(x)) continue;
            ++count;
            if (live[x/2]) {
                ++hits;
                multiple += observed[x/2];
                observed[x/2] = true;
            }
        }
        ++raw[count];
        ++survivors[hits];
        if (count == 2) ++paired[hits];
        if (hits == 2 && paired[2] == 1)
            std::printf("First double strike %u %u %u\n", p, v, w);
        if (count == 2 && file)
            std::fprintf(file, "%u,%u,%u,%d,%d\n", p, v, w, int(live[v/2]), int(live[w/2]));
    }
    if (file && std::fclose(file)) std::exit(1);
    Word removed = 0;
    for (Word i = 0; i < half; ++i) {
        assert(after[i] == (live[i] && !observed[i]));
        removed += observed[i];
    }
    assert(removed + multiple == survivors[1] + 2*survivors[2]);
    std::printf("Raw 0/1/2 %u %u %u\n", raw[0], raw[1], raw[2]);
    std::printf("Prior survivors 0/1/2 %u %u %u\n", survivors[0], survivors[1], survivors[2]);
    std::printf("Raw pairs with 0/1/2 survivors %u %u %u\n", paired[0], paired[1], paired[2]);
    std::printf("Removed %u duplicate strikes %u audit %.6f\n", removed, multiple, cpu()-start);
}

int main(int argc, char** argv) {
    assert(argc <= 2);
    const double start = cpu();
    Mask trial(end_limit/8, true);
    for (Word d = 3; d*d < end_limit; d += 2) {
        for (Word j = (d*d-1)/8; j < trial.size(); j += d) trial[j] = false;
    }
    std::vector<Word> primes;
    for (Word j = limit/8; j < trial.size(); ++j) {
        if (trial[j]) primes.push_back(8*j+1);
    }
    std::vector<Pair> saved(primes.size()), control(primes.size());
    std::printf("New primes %zu common setup %.6f\n", primes.size(), cpu()-start);
    const double setup = cpu();
    Mask live(half, true);
    for (Word j = 1; j < half; j += 3) live[j] = false;
    Word count = 0;
    for (Word j = 1; j < limit/8; ++j) {
        if (!trial[j]) continue;
        strike(live, 8*j+1);
        ++count;
    }
    std::printf("Prior sieve %.6f\n", cpu()-setup);
    report(live, limit, count, 0);
    const double direct = cpu();
    Mask reference = live;
    for (Word p : primes) strike(reference, p);
    std::printf("Original %.6f\n", cpu()-direct);
    for (int i = 0; i < 2; ++i) {
        if (i == 0) assert(extend<Separate>("Separate", primes, live, control) == reference);
        assert(extend<Combined>("Combined", primes, live, saved) == reference);
        assert(saved == control);
        assert(extend<Euclid>("Euclid", primes, live, saved) == reference);
        assert(saved == control);
        if (i != 0) assert(extend<Separate>("Separate", primes, live, control) == reference);
    }
    report(reference, end_limit, count + primes.size(), 0);
    audit(primes, live, reference, saved, argc == 2 ? argv[1] : nullptr);
    std::printf("Total CPU seconds %.6f\n", cpu()-start);
}
