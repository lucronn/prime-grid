#include "signed_wave.h"
#include "gfn_discovery_sign_tag.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>

using namespace grouped;

struct Stats {
    U walked = 0;
    U confirms = 0;
    U hits = 0;
    U longest = 0;
    U buckets_used = 0;
    U warp_steps = 0;
};

using Tags = std::array<U, 2*axes>;

Stats walk(const Tags& tags, const Plan& plan, const Position& p) {
    constexpr U end = 4095;
    std::array<U, 2048> heads, counts{};
    std::array<U, axes> links;
    heads.fill(end);
    Stats stats;
    for (U i = 0; i < axes; ++i) {
        const U tag = tags[i], bucket = tag & 2047;
        links[i] = ((tag >> 11) << 12) | heads[bucket];
        heads[bucket] = i;
        stats.buckets_used += counts[bucket] == 0;
        stats.longest = std::max(stats.longest, ++counts[bucket]);
    }
    U longest_probe = 0;
    for (U j = 0; j < axes; ++j) {
        const U tag = tags[axes+j];
        U i = heads[tag & 2047], length = 0;
        while (i != end) {
            assert(i < axes && length < axes);
            ++length;
            const U link = links[i];
            if ((link >> 12) == (tag >> 11)) {
                ++stats.confirms;
                const Big base = Big(16)*plan.left.value[i]*plan.right.value[j];
                if (p.power(base).value()+p.one.value() == p.q) ++stats.hits;
            }
            i = link & end;
        }
        stats.walked += length;
        longest_probe = std::max(longest_probe, length);
        if (j % 32 == 31) {
            stats.warp_steps += longest_probe;
            longest_probe = 0;
        }
    }
    return stats;
}

int main() {
    static_assert(sizeof(U) == 4 && sizeof(Stats) == 24 && axes % 32 == 0);
    Plan plan;
    std::array<uint16_t, 283076> table;
    std::array<U, 16> parameters;
    assert(std::fread(&plan, sizeof(plan), 1, stdin) == 1);
    assert(std::fread(table.data(), sizeof(table), 1, stdin) == 1);
    assert(std::fread(parameters.data(), sizeof(parameters), 1, stdin) == 1);
    W k;
    while (std::fread(&k, sizeof(k), 1, stdin) == 1) {
        Big root;
        assert(std::fread(&root, sizeof(root), 1, stdin) == 1);
        Join<true,true> job(k);
        job.root = Digits(root);
        job.folded = true;
        const Position& p = job.position;
        assert(job.multiply(job.root, job.root).value()+p.one.value() == p.q);
        Keys keys;
        job.initialize(k, plan, table.data());
        job.output(plan.left, false, keys.data());
        job.expand(plan);
        job.output(plan.right, true, keys.data()+axes);
        assert(job.calls == 14975);
        const Index index(k, parameters.data());
        Tags low, affine;
        for (U i = 0; i < keys.size(); ++i) {
            const Big value = keys[i].value();
            assert(0 < value && value < p.q);
            const Digits opposite(p.q-value);
            low[i] = signed_tag(keys[i], U(p.q));
            assert(low[i] == signed_tag(opposite, U(p.q)));
            affine[i] = index.tag(value & 1 ? opposite : keys[i]);
        }
        const auto a = walk(low, plan, p);
        const auto b = walk(affine, plan, p);
        assert(a.hits == b.hits);
        assert(std::fwrite(&a, sizeof(a), 1, stdout) == 1);
        assert(std::fwrite(&b, sizeof(b), 1, stdout) == 1);
    }
    assert(std::feof(stdin));
}
