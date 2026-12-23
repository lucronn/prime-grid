// Ordered host scheduler for the two shifted direct GFN checks.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <stdexcept>

namespace rectangular {
constexpr int span = 1 << 20;
using Bits = std::array<uint8_t, span/8>;

template<size_t Count>
struct FixedWord {
    std::array<uint32_t, Count> limbs{};

    static FixedWord read(const Bits& data, int start, int width) {
        FixedWord chunk;
        if (start < 0 || width <= 0 || width > int(chunk.limbs.size()*32) || start > span-width)
            throw std::invalid_argument("invalid chunk extent");
        for (int i = 0; i < width; ++i) {
            const int pos = start+width-1-i;
            const uint32_t bit = (data[pos/8] >> (7-pos%8)) & 1u;
            chunk.limbs[i/32] |= bit << (i%32);
        }
        return chunk;
    }

    // An overflow invalidates the entire attempt, including these mutable sums.
    void accumulate(uint32_t scale, const FixedWord& chunk, uint32_t weight) {
        if (scale > 2 || weight > 33) throw std::invalid_argument("bad correction scale");
        uint64_t carry = 0;
        for (size_t j = 0; j < limbs.size(); ++j) {
            const uint64_t x = uint64_t(limbs[j])*scale + uint64_t(chunk.limbs[j])*weight + carry;
            limbs[j] = uint32_t(x);
            carry = x >> 32;
        }
        if (carry) throw std::overflow_error("correction overflow");
    }

    int top() const {
        for (int j = int(limbs.size())-1; j >= 0; --j)
            if (limbs[j]) return 32*j+31-__builtin_clz(limbs[j]);
        return -1;
    }

    bool bit(int i) const {
        return i >= 0 && i < int(limbs.size()*32) && ((limbs[i/32] >> (i%32)) & 1u);
    }
};

using Word = FixedWord<66>;

struct Plan {
    int buckets, block, odd_run, dyadic_run;

    int level(int d) const { return (d+buckets-1)/buckets; }
    int interiors() const { return (span-1)*buckets/(block*buckets+1); }
    int first() const { return span - interiors()*block - level(interiors()); }
    int seed() const { return buckets+3; }
    int sample() const { return buckets+4; }

    void check() const {
        if (buckets < 8 || buckets > 17 || block < 1536 || block > 2049 ||
            odd_run < 1 || dyadic_run < 1 || std::max(odd_run,dyadic_run) > block-2)
            throw std::invalid_argument("unsupported check layout");
    }
};

struct Result {
    Word odd, dyadic;
    unsigned mask = 0;
};

// Image numbers are whole, disjoint buffers. For c>1 use the original J
// as the first saved factor. The last saved factor dies before the scan.
template<class Engine>
int cache_run(Engine& ops, int joint, int cached, int saved, int c) {
    if (c == 1) return joint;
    ops.copy(cached, joint);
    int length = 1;
    for (int i = 30-__builtin_clz(unsigned(c)); i >= 0; --i) {
        if (length > 1) ops.copy(saved, cached);
        for (int j = 0; j < length; ++j) ops.square(cached, false);
        ops.multiply(cached, cached, length == 1 ? joint : saved);
        length *= 2;
        if ((c >> i) & 1) {
            ops.square(cached, false);
            ops.multiply(cached, cached, joint);
            ++length;
        }
    }
    if (length != c) throw std::logic_error("wrong length of cached power");
    return cached;
}

template<class Engine>
bool finish(Engine& ops, const Plan& plan, bool dyadic, const Word& correction) {
    const int b = plan.buckets, n = plan.interiors();
    const int joint = dyadic ? b : 3;
    const int cache = dyadic ? b+1 : 4;
    const int out = cache+1;
    const int width = plan.block + dyadic;
    const int run = dyadic ? plan.dyadic_run : plan.odd_run;
    const int shift = plan.first() + (dyadic ? plan.level(n) : 0);
    const unsigned lead = dyadic ? 1 : 1+2*(n%b);
    ops.row(dyadic);
    if (!dyadic) {
        for (int j = b-2; j >= 1; --j) ops.multiply(j,j,j+1);
        for (int j = 3; j < b; ++j) ops.multiply(2,2,j);
        ops.multiply(3,1,2);
        ops.multiply(3,3,0);
        ops.square(3,false);
        ops.multiply(3,1,3);
    }
    const int cached = cache_run(ops, joint, cache, out, run);
    const int tail = (width-1)%run;
    const int top = std::max({shift+31-__builtin_clz(lead), width-run,
                              correction.top(), dyadic ? 0 : 31-__builtin_clz(unsigned(2*b))});
    bool started = false;
    auto inject = [&](int source) {
        if (started) ops.multiply(out,out,source);
        else ops.copy(out,source);
        started = true;
    };
    for (int i = top; i >= 0; --i) {
        if (i < top) ops.square(out,correction.bit(i));
        else if (correction.bit(i)) {
            ops.three(out);
            started = true;
        }
        if (i >= shift && i-shift < 32 && ((lead >> (i-shift)) & 1u)) inject(plan.seed());
        if (!dyadic) {
            if (i == 0) {
                inject(1);
                inject(0);
            }
            if (i == 1) inject(2);
            if (i < 32 && ((unsigned(2*b) >> i) & 1u)) inject(b-1);
        }
        if (i >= 1 && i < width && (width-i)%run == 0) inject(cached);
        if (i >= 1 && i <= tail) inject(joint);
        if (!started) throw std::logic_error("empty scan head");
    }
    return ops.same(out,plan.sample());
}

// A failed capture, operation or comparison grants no permission to commit.
// Fresh invocations initialize every accumulator from the new sample stream.
template<class Engine>
Result evaluate(Engine& ops, const Plan& plan, const Bits& data) {
    plan.check();
    const int b = plan.buckets, n = plan.interiors();
    Result result;
    int start = 0;
    ops.capture(plan.seed(),0);
    for (int d = n; d >= 0; --d) {
        const int width = d == n ? plan.first() : plan.block + (d%b == 0);
        const auto chunk = Word::read(data,start,width);
        start += width;
        ops.capture(plan.sample(),n-d+1);
        ops.row(false);
        result.odd.accumulate(1,chunk,1+2*(d%b));
        if (d) {
            const int slot = (d-1)%b;
            if (n-d < b) ops.copy(slot,plan.sample());
            else ops.multiply(slot,slot,plan.sample());
        }
        ops.row(true);
        const bool drop = d != n && d%b == 0;
        result.dyadic.accumulate(drop ? 2 : 1,chunk,1);
        if (d == n) ops.copy(b,plan.sample());
        else if (d) {
            if (drop) ops.square(b,false);
            ops.multiply(b,b,plan.sample());
        }
    }
    if (start != span) throw std::logic_error("wrong endpoint");
    if (ops.zero(plan.sample())) result.mask |= 4;
    if (!finish(ops,plan,false,result.odd)) result.mask |= 1;
    if (!finish(ops,plan,true,result.dyadic)) result.mask |= 2;
    return result;
}
} // namespace rectangular
