// Compare one full PRPLL P-1 stage-two interval at equal table capacities.
// Build against gpuowl 1f58cbc624bc8659f01ee556398bf164f32a500d:
// clang++ -O3 -std=c++20 -flto -Wl,-dead_strip -Ichecked-prpll/src \
//     stage2_scaled.cpp checked-prpll/build-metal/Pm1.o -o stage2_scaled
#include "Pm1.h"

#include <bit>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <stdexcept>
#include <string_view>

namespace {
void check(bool ok, const char* message) {
    if (!ok) throw runtime_error(message);
}

struct Interval {
    u32 lo, hi;
    vector<u32> primes;
    vector<bool> prime;

    Interval(u32 b1, u32 b2) : lo(b1), hi(b2), prime(hi + 1, true) {
        // Audit the segmented PRPLL sieve against an ordinary sieve.
        prime[0] = prime[1] = false;
        for (u32 p = 2; p*p <= hi; ++p) {
            if (!prime[p]) continue;
            for (u32 q = p*p; q <= hi; q += p) prime[q] = false;
        }
        pm1::forEachPrime(lo + 1, hi, [&](u64 q) {
            check(prime[q] && (primes.empty() || primes.back() < q), "invalid sieve entry");
            primes.push_back(q);
        });
        check(size_t(count(prime.begin() + lo + 1, prime.end(), true)) == primes.size(),
              "sieves disagree");
    }
};

// Binary exponentiation in Gpu::exponentiate. Count products and squares
// equally here. Table checksums and data motion are separate costs.
u32 powerCost(u64 e) {
    check(e > 0, "unexpected zero exponent");
    return bit_width(e) + popcount(e) - 2;
}

struct Counts {
    u32 wheel, scale, limit;
    u32 pairs = 0, first = UINT32_MAX, last = 0, setup = 0;
    u32 products(u32 primes) const {
        return primes - pairs + 2 * (last - first) + setup;
    }
};

struct Item {
    u32 k, n;
};

// A(k) - B(n) = x^((kD)^2) - x^((gn)^2). Enumerate q's later
// neighbours in increasing order by solving gn = -q (mod D).
// Within a fixed q mod g and {+c,-c} mod 2D, the two sides have
// interval neighbourhoods. If a matching skips the earliest edge,
// exchanging the two crossed edges preserves both distance bounds.
Counts schedule(const Interval& range, u32 d, u32 g, u32 capacity, vector<Item>* out) {
    const u32 m = pm1::stage2MaxM(d, capacity);
    check(d % 2 == 0 && m >= d/2 && gcd(d, g) == 1 && u64(g)*d/2 < range.lo,
          "invalid scale or table");
    check(pm1::stage2TableSize(d, m) == capacity, "capacity mismatch");
    Counts c{d, g, m};
    vector<u32> offset(d);
    for (u32 b = 1; b < d; ++b) offset[d - (b*g)%d] = b;
    vector<bool> available = range.prime;
    if (out) out->clear();
    for (u32 q : range.primes) {
        if (!available[q]) continue;
        const u32 first = offset[q % d];
        i64 b = first < d/2 ? i64(first) : i64(first) - d;
        for (u32 n = first; n < m; n += d) {
            const u64 other = q + 2ULL*g*n;
            if (other > range.hi) break;
            if (available[other]) {
                available[other] = false;
                ++c.pairs;
                b = n;
                break;
            }
        }
        const u32 k = (q + g*b) / d;
        c.first = min(c.first, k);
        c.last = max(c.last, k);
        if (out) out->push_back({k, u32(abs(b))});
    }
    check(c.first > 0 && c.first <= c.last, "no centers");
    u64 end = m - 1;
    while (gcd(end, d) != 1) --end;
    const u64 gg = u64(g)*g, dd = u64(d)*d;
    // Form y = x^(g*g) once. buildTable uses y for the two powers
    // and two multiplies per advance except the last, which only needs
    // R. startK uses the original x for three powers.
    c.setup = powerCost(gg) + powerCost(8) + powerCost(end*end)
            + (end > 1 ? end - 2 : 0) + powerCost(dd*c.first*c.first)
            + powerCost(dd*(2*c.first+1)) + powerCost(2*dd);
    return c;
}

void audit(const Interval& range, const Counts& c, const vector<Item>& items,
           const vector<u32>& controls) {
    vector<bool> seen(range.hi + 1);
    u32 pairs = 0, covered = 0;
    for (auto [k, n] : items) {
        check(n > 0 && n < c.limit && gcd(n, c.wheel) == 1, "invalid table entry");
        const i64 center = i64(k)*c.wheel, delta = i64(n)*c.scale;
        u32 hits = 0;
        for (i64 r : {center - delta, center + delta}) {
            if (r <= range.lo || r > range.hi || !range.prime[r]) continue;
            if (seen[r]) continue;  // a single can overlap an earlier pair
            check((center*center - delta*delta) % r == 0, "bad exponent identity");
            seen[r] = true;
            ++hits;
            ++covered;
        }
        check(hits > 0, "redundant item");
        pairs += hits == 2;
    }
    check(covered == range.primes.size() && pairs == c.pairs &&
          items.size() + pairs == covered, "incomplete coverage");
    for (u32 r : controls) {
        if (r <= range.lo || r > range.hi) continue;
        auto it = find_if(items.begin(), items.end(), [&](Item a) {
            return abs(i64(a.k)*c.wheel - r) == i64(a.n)*c.scale;
        });
        check(it != items.end(), "missing historical control");
        printf("control,%u,%u,%u,%u,%u,%u,%u,%u\n", range.lo, range.hi, c.wheel,
               c.scale, c.limit, r, it->k, it->n);
    }
}

void compare(const Interval& range, u32 capacity, const vector<u32>& controls) {
    const u32 total = range.primes.size();
    Counts best{}, standard{};
    for (u32 d : pm1::stage2Ds()) {
        if (!pm1::stage2MaxM(d, capacity)) continue;
        u32 g = 1;
        for (u32 factor : {1, 3, 5, 7, 11, 13, 17, 19}) {
            if (d % factor == 0 && factor != 1) continue;
            g *= factor;
            if (u64(g)*d/2 >= range.lo) break;
            const auto c = schedule(range, d, g, capacity, nullptr);
            if (g == 1 && (!standard.wheel || c.products(total) < standard.products(total)))
                standard = c;
            if (!best.wheel || c.products(total) < best.products(total)) best = c;
            printf("trial,%u,%u,%u,%u,%u,%u,%u,%u,%u,%u,%u,%u\n", range.lo, range.hi,
                   capacity, d, g, c.limit, total, c.pairs, c.first, c.last, c.setup,
                   c.products(total));
        }
    }
    vector<Item> items;
    for (auto c : {standard, best}) {
        const auto repeat = schedule(range, c.wheel, c.scale, capacity, &items);
        check(c.products(total) == repeat.products(total), "unstable count");
        audit(range, c, items, controls);
        if (c.scale == 1) {
            const auto plan = pm1::planStage2(range.lo, range.hi, c.wheel, c.limit, range.hi);
            check(plan.nPrimes == total && plan.nPairs == c.pairs &&
                  plan.nNeeded == items.size(), "PRPLL comparison failed");
        }
    }
    printf("pass,%u,%u,%u,%u,%u,%u,%u,%u,%.6f\n", range.lo, range.hi, capacity, standard.wheel,
           standard.products(total), best.wheel, best.scale, best.products(total),
           100.0*(1.0 - double(best.products(total))/standard.products(total)));
}

// A fourth-power comparison catches orders dividing a^2+b^2 as well as
// a-b and a+b. Enumerate the extra prime orders, including accidental
// coverage just past B2 in the original second-power schedule.
u32 modPower(u64 value, u32 power, u32 prime) {
    u64 result = 1;
    while (power) {
        if (power & 1) result = result * value % prime;
        power >>= 1;
        value = value * value % prime;
    }
    return u32(result);
}

void extraOrders(const Interval& range, u32 wheel, u32 scale, u32 degree) {
    vector<Item> items;
    const auto plan = schedule(range, wheel, scale, 96, &items);
    audit(range, plan, items, {});
    vector<u64> orders;
    // Recompute the full degree-two schedule when extending its bound.
    // Report the cost before crediting matches beyond 30 million.
    const u32 limit = 30'000'000;
    const u32 cost = plan.products(range.primes.size());
    printf("plan,%u,%u,%u,%u,%u,%u\n", degree, range.hi, wheel, scale, cost, plan.last-plan.first);
    for (u32 r : range.primes) if (r > limit) orders.push_back(r);
    const u64 maxA = u64(plan.last) * wheel;
    const u64 maxB = u64(plan.limit) * scale;
    const u32 root = u32(sqrt(double(maxA*maxA + maxB*maxB))) + 1;
    vector<bool> prime(maxA + maxB + 1);
    pm1::forEachPrime(range.hi + 1, maxA + maxB, [&](u64 p) { prime[p] = true; });
    vector<vector<u64>> terms(plan.limit);
    vector<u32> offsets;
    for (auto [k, n] : items) {
        const u64 a = u64(k)*wheel, b = u64(n)*scale;
        check(a > b && gcd(a,b) == 1 && (a+b)%2, "nonprimitive pair");
        if (prime[a+b]) orders.push_back(a+b);
        if (prime[a-b]) orders.push_back(a-b);
        if (degree == 2) continue;
        if (terms[n].empty()) {
            terms[n].resize(plan.last+1);
            offsets.push_back(n);
        }
        terms[n][k] = a*a+b*b;
    }

    if (degree == 4) {
        // Only primes s = 1 mod 4 divide a primitive odd sum of squares.
        // For each table offset n, strike k = +/- n * scale * sqrt(-1) / wheel.
        pm1::forEachPrime(5, root, [&](u32 s) {
            if (s%4 != 1 || wheel%s == 0 || scale%s == 0) return;
            u64 z = 1;
            for (u32 base = 2; z*z%s != s-1; ++base) z = modPower(base, (s-1)/4, s);
            const u64 step = (z * scale % s) * modPower(wheel, s-2, s) % s;
            for (u32 n : offsets) {
                const u32 start = u32(step*n%s);
                if (!start) continue;
                for (u32 first : {start, s-start}) {
                    for (u32 k = first; k <= plan.last; k += s) {
                        auto& value = terms[n][k];
                        if (!value) continue;
                        check(value % s == 0, "incorrect quadratic strike");
                        if (s > range.hi) orders.push_back(s);
                        do { value /= s; } while (value % s == 0);
                    }
                }
            }
        });
        for (auto [k,n] : items) {
            const auto left = terms[n][k];
            check(left == 1 || left > root, "missed small divisor");
            if (left > range.hi) orders.push_back(left);
        }
    }
    std::sort(orders.begin(), orders.end());
    orders.erase(std::unique(orders.begin(), orders.end()), orders.end());
    if (degree == 4)
        check(std::binary_search(orders.begin(), orders.end(), 94517317), "missed fourth-power control");
    for (u64 r : orders) printf("%u,%llu\n", degree, (unsigned long long)r);
}
} // namespace

int main(int argc, char** argv) try {
    if (argc == 2 && std::string_view(argv[1]) == "--extra-orders") {
        const Interval range(2'000'000, 30'000'000);
        extraOrders(range, 210, 2431, 2);
        extraOrders(range, 420, 143, 4);
        extraOrders(Interval(2'000'000, 32'000'000), 210, 2431, 2);
        return 0;
    }
    vector<u32> controls;
    for (int i = 1; i < argc; ++i) controls.push_back(stoul(argv[i]));
    for (u32 b1 : {1'780'000, 2'000'000}) {
        for (u32 b2 : {20'000'000, 30'000'000}) {
            const Interval range(b1, b2);
            for (u32 capacity : {4, 12, 24, 48, 96}) compare(range, capacity, controls);
        }
    }
} catch (const exception& error) {
    fprintf(stderr, "%s\n", error.what());
    return 1;
}
