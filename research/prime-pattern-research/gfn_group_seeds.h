#pragma once
// Shared seed construction and canonical axis output for host screen replays.
#include "gfn_inverse_gate.cuh"
#include <array>
#include <cassert>

namespace grouped {
using namespace progression;
constexpr Big radix = Big(1) << 87;
constexpr U forward = 600, inverse = 856, half = 991, scale16 = 554;

struct Factor {
    U prime, offset, cofactor, left, right;
};
struct Group {
    U product, count;
    Factor factors[3];
};
struct Mark {
    U input, output;
};
struct Plan {
    Axis left, right;
    Group groups[135];
    Mark marks[80];
    U two;
};

template<bool Diagonal, bool Audit>
struct Join {
    Position position;
    Digits cache[1024];
    U calls = 0;
    U wide = 0;

    explicit Join(W k) : position(k) {}

    Digits multiply(Digits x, Digits y) {
        ++calls;
        Digits z = position.multiply(x,y);
        assert(z.value() < position.q);
        return z;
    }

    Digits squares(Digits z, U steps) {
        calls += steps;
        if constexpr (Diagonal) {
            if (steps > 2 && position.q < (Big(1) << 84)) {
                for (U i=0; i<steps; ++i) {
                    z = inverse_gate::square(z,position.modulus,0);
                    if constexpr (Audit) assert(z.value() < 2*position.q);
                }
                const Big value = z.value();
                assert(value < 2*position.q);
                return Digits(value >= position.q ? value-position.q : value);
            }
        }
        for (U i=0; i<steps; ++i) {
            z = position.multiply(z,z);
            if constexpr (Audit) assert(z.value() < position.q);
        }
        assert(z.value() < position.q);
        return z;
    }

    Digits grouped_inverse(W k, const Group& group, const uint16_t* table) {
        const U product = group.product;
        U t = 0;
        for (U i=0; i<group.count; ++i) {
            const Factor f = group.factors[i];
            const U entry = table[f.offset+k%f.prime];
            assert(entry && entry < f.prime);
            t += entry*f.cofactor;
        }
        if (t >= product) t -= product;
        if (t >= product) t -= product;
        assert(t < product);
        U inv = product;
        for (int i=0; i<4; ++i) inv *= 2-product*inv;
        Big num = radix+position.q*t;
        Big x = 0;
        for (int j=0; j<3; ++j) {
            const U digit = U(num)*inv;
            x |= Big(digit) << (32*j);
            assert(num >= W(digit)*product);
            num = (num-W(digit)*product) >> 32;
        }
        assert(num == 0 && x < radix && x*product == radix+position.q*t);
        wide += x >= position.q;
        return squares(Digits(x),23);
    }

    void initialize_forward(const Plan& plan) {
        for (U i=1; i<=plan.left.seeds; ++i) {
            const U p = plan.left.code[i];
            const W fourth = W(p)*p*p*p;
            const Big input = p == 2 ? Big(1) << 64 : Big(fourth)*fourth;
            assert(input < radix);
            Digits start = multiply(Digits(input),position.scale);
            cache[forward+i] = squares(start,p == 2 ? 17 : 20);
        }
    }

    void initialize(W k, const Plan& plan, const uint16_t* table) {
        initialize_forward(plan);
        for (U i=0; i<135; ++i)
            cache[inverse+i] = grouped_inverse(k,plan.groups[i],table);
        cache[half] = squares(Digits(Big(1) << 23),17);
    }

    void expand(const Plan& plan) {
        // The left keys have been consumed. Preserve the high seed slots.
        cache[scale16] = squares(cache[half],2);
        for (U i=0; i<84; ++i) {
            const auto& f = plan.groups[i].factors;
            cache[386+2*i] = multiply(cache[inverse+i],cache[f[2].left]);
            cache[387+2*i] = multiply(cache[inverse+i],cache[f[0].left]);
        }
        // All 168 temporary products must be visible before these reads.
        for (U i=0; i<135; ++i) {
            const Group& g = plan.groups[i];
            const auto& f = g.factors;
            if (g.count == 3) {
                cache[f[0].right] = multiply(cache[386+2*i],cache[f[1].left]);
                cache[f[1].right] = multiply(cache[386+2*i],cache[f[0].left]);
                cache[f[2].right] = multiply(cache[387+2*i],cache[f[1].left]);
            } else if (g.count == 2) {
                cache[f[0].right] = multiply(cache[inverse+i],cache[f[1].left]);
                cache[f[1].right] = multiply(cache[inverse+i],cache[f[0].left]);
            } else {
                cache[f[0].right] = cache[inverse+i];
            }
        }
        cache[plan.two] = cache[half];
        // Scaled copies read only completed, unscaled right seeds.
        for (const Mark& m : plan.marks)
            cache[m.output] = multiply(cache[m.input],cache[scale16]);
    }

    void output(const Axis& axis, bool right, Digits* keys) {
        // The left plan uses remapped operand codes and nodes starting at slot 1.
        U first = axis.seeds+1;
        for (U end : axis.ends) {
            for (U i=first; i<end; ++i) {
                cache[right ? i : i-axis.seeds] = position.assemble(axis.code[i],cache);
                ++calls;
            }
            first = end;
        }
        for (U code : axis.output) {
            const Big value = position.assemble(code,cache).value();
            calls += 1+bool(code >> 20);
            Digits key(right ? position.q-value : value);
            assert(key.value() < position.q);
            *keys++ = key;
        }
    }
};

using Keys = std::array<Digits,2*axes>;

template<bool Diagonal, bool Audit=true>
std::array<U,2> generate(W k, const Plan& plan, const uint16_t* table, Keys& keys) {
    Join<Diagonal,Audit> row(k);
    row.initialize(k,plan,table);
    row.output(plan.left,false,keys.data());
    row.expand(plan);
    row.output(plan.right,true,keys.data()+axes);
    assert(row.calls == 15364);
    return {row.calls,row.wide};
}
} // namespace grouped
