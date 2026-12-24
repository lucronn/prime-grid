// Replay the actual register, shared and global layout a field at a time.
#include "gfn_discovery_trit_wings.cuh"
#include "gfn_discovery_trit_dense.h"
#include "gfn_dither_ntt.h"
#include <cassert>
#include <memory>
#include <vector>

namespace trit_wings {
using dither_ntt::detail::power;

static S centered(I value, S q) {
    value %= q;
    if (value < -q/2) value += q;
    if (value > q/2) value -= q;
    return S(value);
}

static Root encode(I value, S q) {
    const S w = centered(value, q);
    const I mag = (I(w < 0 ? -w : w) * (I(1)<<32) + q/2)/q;
    assert(mag < (I(1)<<31));
    return {w, S(w < 0 ? -mag : mag)};
}

// Root index within a layer is the bit reversal of the ordinary residue order.
static void generate(Column& col, Bank& bank, int kind, S q, S base, S normalization) {
    const U root = dither_ntt::detail::root_of_order(2*leaves, q);
    const S r = centered(I(1)<<32, q);
    const S b8 = S(power(base, 8, q));
    const S twist_unit = kind == 2 ? centered(I(r)*power(b8, q-2, q), q) : r;
    std::vector<S> powers(leaves);
    powers[0] = 1;
    for (int d = 0; d < 18; ++d) {
        const int span = 1<<d;
        const S factor = S(power(root, leaves/(2*span), q));
        for (int j = 0; j < span; ++j) powers[span+j] = S(I(factor)*powers[j]%q);
        const int local = d == 0 || d == 17 ? 0 : (d-1)%4;
        const int start = d-local;
        for (int j = 0; j < span; ++j) {
            const int g = j & ((1<<local)-1);
            const int group = j >> local;
            const int slot = span + (g<<start) + group;
            const bool swap = d >= 5 && d < 17 && ((j>>(local&1)) & 1);
            const bool reverse = swap && (local&1);
            const S w = powers[span+j], inv = q - powers[2*span-1-j];
            assert(I(w)*inv%q == 1);
            const Root fw = encode(reverse ? inv : w, q);
            const Root bw = encode(swap ? w : inv, q);
            if (d < 9) {
                col.f[slot] = fw;
                col.b[slot] = bw;
                if (d < 4) {
                    for (int i = 0; i < 8; ++i)
                        col.modified[slot][i] = encode(I(w)*power(base, i, q), q);
                }
            } else if (d < 17) {
                bank.f[slot-512] = fw;
                bank.b[slot-512] = bw;
            } else {
                auto correction = [&](S t) -> S {
                    if (kind == 0) return 0;
                    if (kind == 1) return centered(I(t == w ? -r : r)*inv, q);
                    const S z = S((I(b8)+q-t)%q);
                    assert(z);
                    return centered((I(r)*b8%q)*power(z, q-2, q), q);
                };
                bank.last[j] = {fw, bw, centered(I(w)*twist_unit, q),
                                correction(w), correction(-w), 0};
            }
        }
    }
    for (int i = 0; i < 8; ++i) {
        col.modified[0][i] = encode(power(base, i, q), q);
        S scale = normalization;
        if (kind == 2) scale = centered(I(scale)*power(base, q-2-i, q), q);
        col.scale[i] = {encode(scale, q), encode(I(scale)*col.b[1].value, q)};
    }
}

// f is a flat coefficient vector. Read/write a 16-column tile in place.
template<int Shift, bool Inverse, bool Prefix>
static void columns(S* f, const Column& col, S q) {
    S x[512][16], scratch[8192], y[16];
    for (int block = 0; block < 256; ++block) {
        for (int lane = 0; lane < 512; ++lane) {
            const int h = (lane >> 4)&1;
            const int row = Inverse ? lane/16 : lane/32 + 16*h;
            const int pos = block*16 + lane%16 + row*4096;
            for (int i = 0; i < 16; ++i) x[lane][i] = f[pos + 32*i*4096];
            if constexpr (!Inverse) entry<Shift, Prefix>(x[lane], col, q, lane&7);
            else run<Shift, 5, true>(x[lane], col.b, lane/16, q);
        }
        for (int lane = 0; lane < 512; ++lane) {
            const int h = (lane >> 4)&1;
            if constexpr (!Inverse) {
                exchange<false>(y, x[lane], h, x[lane^16]);
                run<Shift, 1, false, Prefix>(y, col.f, h, q, &col, lane&7);
                transpose<true, false>(y, scratch, lane);
            } else {
                transpose<true, true>(x[lane], scratch, lane);
            }
        }
        for (int lane = 0; lane < 512; ++lane) {
            transpose<false, Inverse>(x[lane], scratch, lane);
            if constexpr (!Inverse) run<Shift, 5, false>(x[lane], col.f, lane/16, q);
            else run<Shift, 1, true>(x[lane], col.b, (lane>>4)&1, q);
        }
        for (int lane = 0; lane < 512; ++lane) {
            const int h = (lane >> 4)&1;
            const int row = Inverse ? lane/32 + 16*h : lane/16;
            const int pos = block*16 + lane%16 + row*4096;
            if constexpr (Inverse) {
                exchange<true>(y, x[lane], h, x[lane^16]);
                output(y, col, q, lane&7);
            }
            for (int i = 0; i < 16; ++i) f[pos+32*i*4096] = Inverse ? y[i] : x[lane][i];
        }
    }
}

template<int From, int To>
static void reorder_host(S (*x)[16], Tile* scratch, int row, bool fault=false) {
    for (int lane = 0; lane < 256; ++lane) {
        const int sub = 16*row+lane/16;
        move<From, true>(x[lane], scratch, lane, To == 256 ? inverse_mask(sub) : 0);
    }
    for (int lane = 0; lane < 256; ++lane) {
        const int sub = 16*row+lane/16;
        move<To, false>(x[lane], scratch, lane, From == 256 && !fault ? forward_mask(sub) : 0);
    }
}

template<int Kind, int Shift>
static void middle(S* f, const Bank& bank, S q, bool fault) {
    S x[256][16];
    Tile scratch[1088];
    for (int physical = 0; physical < 512; ++physical) {
        const int row = (physical%32)*16 + physical/32;
        S* line = f + physical*4096;
        for (int lane = 0; lane < 256; ++lane) {
            for (int i = 0; i < 16; ++i)
                x[lane][i] = line[(i^forward_mask(row))*256 + outer_lane(lane)];
            run<Shift, 9, false>(x[lane], bank.f, row, q);
        }
        reorder_host<256, 16>(x, scratch, row, fault);
        for (int lane = 0; lane < 256; ++lane)
            run<Shift, 13, false>(x[lane], bank.f, row*16 + lane/16, q);
        reorder_host<16, 1>(x, scratch, row);
        for (int lane = 0; lane < 256; ++lane)
            center<Kind, Shift>(x[lane], bank.last[row*256+lane], q);
        reorder_host<1, 16>(x, scratch, row);
        for (int lane = 0; lane < 256; ++lane)
            run<Shift, 13, true>(x[lane], bank.b, row*16 + lane/16, q);
        reorder_host<16, 256>(x, scratch, row);
        for (int lane = 0; lane < 256; ++lane) {
            run<Shift, 9, true>(x[lane], bank.b, row, q);
            for (int i = 0; i < 16; ++i)
                line[(i^inverse_mask(row))*256 + outer_lane(lane)] = x[lane][i];
        }
    }
}

template<int Kind, int Shift>
static void transform(S* f, const Column& col, const Bank& bank, S q, int fault) {
    columns<Shift, false, Kind == 2>(f, col, q);
    middle<Kind, Shift>(f, bank, q, fault == 3);
    columns<Shift, true, false>(f, col, q);
}

static void compute(S* f, const Column& col, const Bank& bank, S q, int kind, int shift, int fault) {
    if (kind == 0 && shift == 28) transform<0, 28>(f, col, bank, q, fault);
    else if (kind == 0 && shift == 29) transform<0, 29>(f, col, bank, q, fault);
    else if (kind == 1 && shift == 30) transform<1, 30>(f, col, bank, q, fault);
    else if (kind == 2 && shift == 29) transform<2, 29>(f, col, bank, q, fault);
    else if (kind == 2 && shift == 30) transform<2, 30>(f, col, bank, q, fault);
    else std::abort();
}

extern "C" void check(int kind, int shift, S q, S base, S s, S part, S previous,
                      S normalization, U seed, bool faults) {
    auto bank = std::make_unique<Bank>();
    Column col{};
    generate(col, *bank, kind, q, base, normalization);
    std::vector<S> f(n);
    trit_dense::fill(f.data(), kind, q, previous, part, seed);
    compute(f.data(), col, *bank, q, kind, shift, 0);
    trit_dense::verify(f.data(), kind, q, base, s, part, seed);
    if (!faults) return;
    assert(kind == 2);
    std::vector<S> other(n);
    for (int fault = 1; fault <= 3; ++fault) {
        Column bad = col;
        if (fault == 1) bad.modified[0][1] = encode(1, q);
        if (fault == 2) bad.scale[1].plain = encode(I(2)*col.scale[1].plain.value, q);
        trit_dense::fill(other.data(), kind, q, previous, part, seed);
        compute(other.data(), bad, *bank, q, kind, shift, fault);
        int missed = 0;
        for (int i = 0; i < n; ++i) missed += (I(f[i])-other[i])%q != 0;
        assert(missed > 0);
    }
}
} // namespace trit_wings
