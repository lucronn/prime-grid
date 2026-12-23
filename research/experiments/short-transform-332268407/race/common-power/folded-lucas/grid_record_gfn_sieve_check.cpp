// Independent replay of the odd-prime multiplier sieve. Build with C++17 and -O3.
// The only input shared with grid_record_gfn.py is the list of (shift, coefficient).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <utility>
#include <vector>

using u32 = uint32_t;
using u64 = uint64_t;
constexpr u32 limit = 1u << 30, cutoff = 1u << 26, middle = 1u << 24, early = 16381;
constexpr std::pair<u32, u32> records[] = {
    {3551793,599}, {3585539,275}, {3587843,35}, {3589103,1101},
    {3596375,189}, {3601898,1183}, {3602429,1143}, {3604395,851},
    {3605491,1365}, {3605944,65077}, {3606266,669}, {3606447,675},
    {3611476,1087}, {3611815,861}, {3612300,1005}, {3614033,95},
    {3618876,14641}, {3623185,951}, {3627541,1175}, {3629201,1121},
    {3631472,753}, {3635707,639}, {3688853,879}
};

u32 product(u32 a, u32 b, u32 q) { return u64(a)*b % q; }

u32 power(u32 base, u32 e, u32 q) {
    u32 result = 1;
    for (; e; e >>= 1) {
        if (e & 1) result = product(result, base, q);
        base = product(base, base, q);
    }
    return result;
}

// Tonelli-Shanks on a nonzero square. Split the quartic by taking square
// roots of -1 and then of BOTH signed roots, without assuming a generator.
u32 root(u32 x, u32 q) {
    u32 m = __builtin_ctz(q-1), odd = (q-1) >> m;
    u32 z = 3;
    while (power(z, (q-1)/2, q) != q-1) ++z;
    u32 c = power(z, odd, q), t = power(x, odd, q), y = power(x, (odd+1)/2, q);
    while (t != 1) {
        u32 i = 0, u = t;
        while (u != 1) {
            u = product(u, u, q);
            ++i;
        }
        assert(i < m);
        u32 b = power(c, 1u << (m-i-1), q);
        y = product(y, b, q);
        c = product(b, b, q);
        t = product(t, c, q);
        m = i;
    }
    assert(product(y, y, q) == x);
    return y;
}

struct Strike {
    u32 p, first_one, first_five;
};

struct Totals {
    u64 count = 0, sum = 0, fnv = 14695981039346656037ull;
    u32 first = 0, last = 0;
    void append(u32 w) {
        if (!count) first = w;
        ++count;
        sum += w;
        fnv = (fnv ^ w) * 1099511628211ull;
        last = w;
    }
    void show(u32 bound) const {
        std::printf("through %u: %llu survivors, sum %llu, FNV %016llx, extremes %u %u\n",
                    bound, count, sum, fnv, first, last);
    }
};

int main() {
    const auto started = std::clock();
    std::vector<Strike> composite, excluded;
    // Avoid a second copy of the progression table during vector growth.
    excluded.reserve(4'000'000);
    // Enumerate eligible q directly along the progression 8j+1.
    std::vector<uint8_t> eligible(cutoff/8, 1);
    std::vector<uint8_t> small(32768, 1);
    for (u32 p = 3; p < small.size(); p += 2) {
        if (!small[p]) continue;
        for (u32 i = p*p; i < small.size(); i += 2*p) small[i] = 0;
        if (p*p < cutoff) {
            for (u32 j = (p*p-1)/8; j < eligible.size(); j += p) eligible[j] = 0;
        }
        if (p > 3) {
            // The first composite whose least prime factor is p in each class.
            u32 extra = (p % 6 == 1) ? 4 : 2;
            composite.push_back({p, (p*p-1)/6, (p*(p+extra)-5)/6});
        }
    }
    u32 first_cut = 0, middle_cut = 0, rejected_two = 0, rejected_three = 0;
    for (u32 i = 1; i < eligible.size(); ++i) {
        if (!eligible[i]) continue;
        u32 q = 8*i+1, f = 2;
        for (auto [e,k] : records) f = product(f, product(k, power(2,e,q), q)+1, q);
        assert(f);
        u32 inv = power(f, q-2, q), inv6 = power(6, q-2, q);
        u32 a = root(q-1,q), b = root(a,q), c = root(q-a,q);
        std::array<u32,4> roots{b,q-b,c,q-c};
        std::sort(roots.begin(),roots.end());
        assert(std::adjacent_find(roots.begin(),roots.end()) == roots.end());
        for (u32 z : roots) {
            u32 w = product(inv, z, q);
            assert(power(product(f, w, q), 4, q) == q-1);
            if (w == 2 && !rejected_two) rejected_two = q;
            if (w == 3 && !rejected_three) rejected_three = q;
            excluded.push_back({q, product(w+q-1,inv6,q), product(w+q-5,inv6,q)});
        }
        if (q <= early) first_cut = excluded.size();
        if (q <= middle) middle_cut = excluded.size();
    }
    std::printf("root counts %u %u %zu, first strikes for 2 and 3: %u %u\n",
                first_cut, middle_cut, excluded.size(), rejected_two, rejected_three);
    std::vector<uint8_t>().swap(eligible);

    constexpr u32 block = 1u << 22;
    constexpr u32 n1 = (limit+4)/6, n5 = limit/6;
    std::vector<uint8_t> one(block), five(block);
    Totals initial, intermediate, final;
    if (!rejected_three || rejected_three > early) initial.append(3);
    if (!rejected_three || rejected_three > middle) intermediate.append(3);
    if (!rejected_three) final.append(3);
    u64 primes = 1; // include 3
    for (u32 base = 0; base < n1; base += block) {
        u32 len = std::min(n1-base,block);
        std::fill_n(one.data(),len,1);
        std::fill_n(five.data(),len,1);
        if (!base) one[0] = 0;
        if (base+len > n5) five[len-1] = 0;
        auto strike = [&](const Strike &s) {
            auto mark = [&](uint8_t* mask, u32 start) {
                u32 i = start >= base ? start-base : s.p-1-(base-start-1)%s.p;
                for (; i < len; i += s.p) mask[i] = 0;
            };
            mark(one.data(),s.first_one);
            mark(five.data(),s.first_five);
        };
        for (const auto &s : composite) strike(s);
        for (u32 i = 0; i < len; ++i) primes += one[i]+five[i];
        auto collect = [&](Totals &totals) {
            for (u32 i = 0; i < len; ++i) {
                u32 w = 6*(base+i)+1;
                if (one[i]) totals.append(w);
                if (five[i]) totals.append(w+4);
            }
        };
        for (u32 i = 0; i < first_cut; ++i) strike(excluded[i]);
        collect(initial);
        for (u32 i = first_cut; i < middle_cut; ++i) strike(excluded[i]);
        collect(intermediate);
        for (u32 i = middle_cut; i < excluded.size(); ++i) strike(excluded[i]);
        collect(final);
    }
    assert(primes == 54400027 && initial.count == 16389920);
    std::printf("odd primes %llu\n", primes);
    initial.show(early);
    intermediate.show(middle);
    final.show(cutoff);
    std::printf("CPU seconds %.3f\n", double(std::clock()-started)/CLOCKS_PER_SEC);
}
