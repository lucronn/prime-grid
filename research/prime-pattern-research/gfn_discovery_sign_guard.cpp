#include "gfn_group_seeds.h"

#include <algorithm>
#include <cstdio>

#ifdef NDEBUG
#error Compile with assertions enabled for checked I/O and oracle comparisons.
#endif

using namespace grouped;

namespace {
constexpr U stop = 4095, limit = 10;
using Tags = std::array<U,2*axes>;

struct Work {
    U links = 0, warps = 0, deep = 0, equal = 0, hits = 0;
    bool deferred() const { return deep || equal; }
};

template<bool Fast>
Work probe(const Tags& tags, const Plan& plan, const Position& pos) {
    std::array<U,2048> heads;
    std::array<U,axes> links;
    heads.fill(stop);
    for (U i=0; i<axes; ++i) {
        U& head = heads[tags[i] & 2047];
        links[i] = ((tags[i] >> 11) << 12) | head;
        head = i;
    }
    Work work;
    U longest = 0;
    for (U j=0; j<axes; ++j) {
        const U tag = tags[axes+j];
        U i = heads[tag & 2047], length = 0;
        while (i != stop && (!Fast || length < limit)) {
            assert(i < axes && length < axes);
            ++length;
            const U link = links[i];
            if ((link >> 12) == (tag >> 11)) {
                ++work.equal;
                if constexpr (!Fast) {
                    const Big base = Big(16)*plan.left.value[i]*plan.right.value[j];
                    if (pos.power(base).value()+pos.one.value() == pos.q) ++work.hits;
                }
            }
            i = link & stop;
        }
        work.deep += i != stop || length > limit;
        // Only the comparison counters are clipped in the complete reference.
        const U charged = std::min(length,limit);
        work.links += charged;
        longest = std::max(longest,charged);
        if (j%32 == 31) {
            work.warps += longest;
            longest = 0;
        }
    }
    assert(work.links <= limit*axes && work.warps <= limit*(axes/32));
    return work;
}

void controls(const Plan& plan) {
    const Position pos(W(1) << 48);
    Tags tags;
    tags.fill(1);
    std::fill(tags.begin()+axes,tags.end(),2);
    constexpr U top = 0x7fffffff;
    tags[axes] = top;
    for (U i=1; i<=10; ++i) tags[i] = top-i*2048;
    const Work ten = probe<true>(tags,plan,pos);
    assert(!ten.deferred() && ten.links == 10);
    // Index zero is inserted first, so its tag equality is beyond the cap.
    tags[0] = top;
    const Work hidden = probe<true>(tags,plan,pos);
    assert(hidden.deep == 1 && !hidden.equal && hidden.links == 10);
    tags[10] = U(Big(top)+(Big(1) << 31)) & top;
    const Work alias = probe<true>(tags,plan,pos);
    assert(alias.deep == 1 && alias.equal == 1);
    tags.fill(top);
    const Work crowded = probe<true>(tags,plan,pos);
    assert(crowded.deep == axes && crowded.equal == 24000 && crowded.warps == 750);
}

void hidden_hit(const Plan& plan, const Position& pos, const Keys& keys,
                Tags affine, const Tags& low) {
    // The 46-bit control has exactly one natural hit. Move its left key to
    // index zero and put ten synthetic unequal tags ahead of it in its bucket.
    for (U j=0; j<axes; ++j) {
        for (U i=0; i<axes; ++i) {
            if (keys[i].value() != keys[axes+j].value()) continue;
            const Big base = Big(16)*plan.left.value[i]*plan.right.value[j];
            assert(pos.power(base).value()+pos.one.value() == pos.q);
            const U match = low[i];
            assert(match == low[axes+j] && affine[i] == affine[axes+j]);
            Tags test;
            std::fill(test.begin(),test.begin()+axes,match^1);
            std::fill(test.begin()+axes,test.end(),match^2);
            test[0] = test[axes+j] = match;
            for (U n=1; n<=10; ++n) test[n] = match^(n<<11);
            const Work fast = probe<true>(test,plan,pos);
            assert(fast.links == 10 && fast.deep == 1 && !fast.equal && fast.deferred());
            Plan permuted = plan;
            std::swap(permuted.left.value[0],permuted.left.value[i]);
            std::swap(affine[0],affine[i]);
            const Work replay = probe<false>(affine,permuted,pos);
            assert(replay.hits == 1);
            std::fprintf(stderr,"Hidden natural 46-bit pair %u %u recovered\n",i,j);
            return;
        }
    }
    assert(false && "missing positive control");
}

template<class T>
void read(T& item) {
    assert(std::fread(&item,sizeof(item),1,stdin) == 1);
}
} // namespace

int main() {
    static_assert(sizeof(Work)==20 && axes%32==0);
    Plan plan;
    std::array<uint16_t,283076> table;
    std::array<U,16> params;
    read(plan);
    read(table);
    read(params);
    controls(plan);
    W k;
    while (std::fread(&k,sizeof(k),1,stdin)==1) {
        const bool audit = k >> 63;
        k &= ~(W(1)<<63);
        Keys keys;
        if (k < (W(1)<<48)) {
            for (Digits& key : keys) {
                Big raw;
                read(raw);
                key = Digits(raw);
            }
        } else {
            generate<true,false>(k,plan,table.data(),keys);
            if (audit) {
                for (Digits key : keys) {
                    Big reference;
                    read(reference);
                    assert(key.value() == reference);
                }
            }
        }
        const Position pos(k);
        const Index index(k,params.data());
        Tags low, affine;
        for (U i=0; i<2*axes; ++i) {
            const Digits z = keys[i];
            assert(z.value() > 0 && z.value() < pos.q);
            low[i] = (z.a | (z.b << 29)) & 0x7fffffff;
            affine[i] = index.tag(z);
        }
        const Work fast = probe<true>(low,plan,pos);
        const Work full = probe<false>(affine,plan,pos);
        assert(fast.deferred() || full.hits == 0);
        if (pos.q == 43980666437633ULL) hidden_hit(plan,pos,keys,affine,low);
        assert(std::fwrite(&fast,sizeof(Work),1,stdout)==1);
        assert(std::fwrite(&full,sizeof(Work),1,stdout)==1);
    }
    assert(std::feof(stdin));
}
