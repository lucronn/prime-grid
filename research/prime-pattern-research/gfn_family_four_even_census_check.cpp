// Direct axis powers for the 40-bit fourth-power census. Every emitted
// (t,i,j) is also tested with ordinary remainders on the full radix.
#include "../eff-prime-search/quartet_pairs.h"
#include <iostream>
#include <vector>

namespace {
using quartet_pairs::Index;
using quartet_pairs::ScaledProduct;
using quartet_pairs::Wide;
using quartet_pairs::Word;
using quartet_pairs::bucket;
using quartet_pairs::buckets;
using quartet_pairs::require;

constexpr int side = 2675;
using Axis = std::array<Word,side>;
using Hit = std::array<Index,3>;
static_assert(sizeof(Hit)==12);

struct Field {
    ScaledProduct multiply;
    Word scale_squared;

    explicit Field(Word q) : multiply(q) {
        const Word scale = (Wide(1)<<64)%q;
        scale_squared = Wide(scale)*scale%q;
    }

    Word raise(Word a, int squares) const {
        Word value = multiply(a,scale_squared);
        for (int i=0; i<squares; ++i) value = multiply(value,value);
        return value;
    }

    Word reciprocal_key(Word y, Index t) const {
        // q - 1 = 2t * 2^23, so y^(-2^23) = (y^(2^23))^(2t-1).
        const Word power = raise(y,23);
        const Index exponent = 2*t-1;
        Word value = power;
        for (int k=30-__builtin_clz(exponent); k>=0; --k) {
            value = multiply(value,value);
            if ((exponent>>k)&1u) value = multiply(value,power);
        }
        return multiply.q-value;
    }
};

bool direct(Word z, Word q) {
    Word value = Wide(z)*z%q;
    value = 4*Wide(value)*value%q;
    for (int i=0; i<21; ++i) value = Wide(value)*value%q;
    return value==q-1;
}

void scan(const Axis& xs, const Axis& ys, Index t) {
    const Word q = 1+(Word(t)<<24);
    const Field field(q);
    const Word scale = field.raise(2,22);  // 4^(2^21)
    std::array<int,buckets> head;
    std::array<int,side> link;
    Axis keys;
    head.fill(-1);
    // Insert in reverse order so every matching chain visits j in ascending order.
    for (int j=side-1; j>=0; --j) {
        keys[j] = field.reciprocal_key(ys[j],t);
        int& slot = head[bucket(keys[j])];
        link[j] = slot;
        slot = j;
    }
    const Index row = t%side, col = (193*t+73)%side;
    bool found = false;
    std::vector<Hit> hits;
    for (Index i=0; i<side; ++i) {
        const Word match = field.multiply(scale,field.raise(xs[i],23));
        for (int j=head[bucket(match)]; j>=0; j=link[j]) {
            if (keys[j]!=match) continue;
            require(direct(xs[i]*ys[j],q),"false hit");
            if (i==row && Index(j)==col) found = true;
            hits.push_back({t,i,Index(j)});
        }
    }
    require(found==direct(xs[row]*ys[col],q),"probe mismatch");
    if (!hits.empty()) {
        std::cout.write(reinterpret_cast<const char*>(hits.data()),sizeof(Hit)*hits.size());
        require(bool(std::cout),"hit stream failed");
    }
}
} // namespace

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Axis xs,ys;
    for (auto& x : xs) std::cin >> x;
    for (auto& y : ys) std::cin >> y;
    require(bool(std::cin),"axis input");
    Index previous=0, t;
    while (std::cin >> t) {
        require(previous<t && t<(1u<<16),"progression order");
        scan(xs,ys,t);
        previous=t;
    }
    std::cout.flush();
    require(std::cin.eof() && std::cout,"incomplete stream");
}
