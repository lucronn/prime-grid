// Reconstruct both masks using direct square roots and independent prime enumeration.
#include "tonelli.hpp"
#include <cmath>
#include <cinttypes>

constexpr u32 width = 1u << 27;
constexpr u32 cutoff = 2*width;
constexpr u32 population = 6'932'549;
using Bits = std::vector<bool>;

Totals count_labels(const Bits& removed) {
    Totals total;
    for (u32 v = 1; v < width; v += 2)
        if (v % 3 && !removed[v/2]) total.append(v);
    return total;
}

std::array<u32,4> positions(u32 q) {
    const u32 a = (power(2, 83'048'203, q) + q - power(2, 458'270, q)) % q;
    const u32 i = root(q-1, q);
    const u32 b = root(i, q), c = root(q-i, q);
    const u32 inverse = power(a, q-2, q);
    std::array<u32,4> values{b,q-b,c,q-c};
    for (u32& v : values) {
        v = product(v, inverse, q);
        assert(power(product(a, v, q), 4, q) == q-1);
    }
    std::sort(values.begin(), values.end());
    assert(std::adjacent_find(values.begin(), values.end()) == values.end());
    return values;
}

// Bound the product of the most favorable possible local gains.
// Sum upper bounds on log(1/(1-4/(q-1))) in units of 2^-50.
void partner_bound() {
    constexpr u32 block = 1u << 21;
    constexpr u64 scale = 1ull << 50;
    u64 units = 0;
    u32 count = 0;
    std::vector<u32> trial;
    for (u32 p = 3; p < 32768; p += 2) {
        bool prime = true;
        for (u32 d : trial) {
            if (d*d > p) break;
            if (p % d == 0) {
                prime = false;
                break;
            }
        }
        if (prime) trial.push_back(p);
    }
    for (u32 start = cutoff/8; start < (1u<<27); start += block) {
        Bits composite(block);
        for (u32 p : trial) {
            // p^2 = 1 mod 8. The indices of its multiples are spaced by p.
            const u32 first = std::max(start, (p*p-1)/8);
            const u32 offset = ((p*p-1)/8 % p + p - first % p) % p;
            for (u32 j = first+offset; j < start+block; j += p)
                composite[j-start] = true;
        }
        for (u32 j = 0; j < block; ++j) {
            if (composite[j]) continue;
            const u32 q = 8*(start+j)+1;
            if (++count == population) {
                std::printf("ceiling %u %" PRIu64 "\n", q, units);
                return;
            }
            units += (4*scale + q-6)/(q-5);
        }
    }
    assert(false);
}

int main(int argc, char** argv) {
    assert(argc == 2);
    std::FILE* pairs = std::fopen(argv[1], "wx");
    assert(pairs);
    std::fputs("q,v1,v2,live1,live2\n", pairs);
    Bits composite(cutoff/2), old(width/2);
    for (u32 p = 3; p*p < cutoff; p += 2)
        if (!composite[p/2])
            for (u32 m = p*p; m < cutoff; m += 2*p) composite[m/2] = true;
    double log_product = std::log(2.0);
    for (u32 p = 3; p < width; p += 2) {
        if (composite[p/2]) continue;
        log_product -= std::log1p(-1.0/p);
        if (p % 8 != 1) continue;
        for (u32 r : positions(p))
            for (u32 v = r; v < width; v += p)
                if (v & 1) old[v/2] = true;
    }
    const auto before = count_labels(old);
    assert(before.count == 7'189'692 && before.sum == 482497654614514ull);
    assert(before.fnv == 0xf7a53326048f14a7ull);
    const double prior = std::exp(log_product);
    Bits single(width/2), paired(width/2), first(width/2);
    u32 singles = 0, doubles = 0, raw = 0, eligible = 0;
    for (u32 q = width+1; q < cutoff; q += 2) {
        if (composite[q/2]) continue;
        log_product -= std::log1p(-1.0/q);
        if (q % 8 != 1) continue;
        ++eligible;
        u32 hits[2]{}, live[2]{};
        int count = 0, alive = 0;
        for (u32 v : positions(q)) {
            if (v >= width || !(v & 1) || v % 3 == 0) continue;
            assert(count < 2);
            hits[count++] = v;
            if (!old[v/2]) live[alive++] = v;
        }
        if (count == 2) {
            ++raw;
            const u32 v = hits[0], w = hits[1];
            std::fprintf(pairs, "%u,%u,%u,%d,%d\n", q, v, w, !old[v/2], !old[w/2]);
        }
        if (alive) first[live[0]/2] = true;
        if (alive == 1) {
            single[live[0]/2] = true;
            ++singles;
        } else if (alive == 2) {
            paired[live[0]/2] = paired[live[1]/2] = true;
            ++doubles;
        }
    }
    assert(std::fclose(pairs) == 0);
    assert(eligible == 1'756'523 && raw == 391'353);
    assert(singles == 241'652 && doubles == 10'145);
    u32 only_single = 0, only_paired = 0, both = 0, extra = 0;
    for (u32 i = 0; i < width/2; ++i) {
        if (single[i] && paired[i]) ++both;
        else if (single[i]) ++only_single;
        else if (paired[i]) ++only_paired;
        if (paired[i] && !first[i]) ++extra;
        if (single[i] || paired[i]) old[i] = true;
    }
    const auto after = count_labels(old);
    assert(after.count == population && after.sum == 465255793382247ull);
    assert(after.fnv == 0x76915a6afb8317aaull);
    assert(only_single + only_paired + both == before.count-after.count);
    std::printf("single_only %u pair_only %u both %u extra %u\n",
                only_single, only_paired, both, extra);
    std::printf("products %.14f %.14f\n", prior, std::exp(log_product));
    partner_bound();
}
