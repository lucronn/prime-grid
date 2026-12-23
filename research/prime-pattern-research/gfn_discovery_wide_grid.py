"""Supply and four-level butterfly test for a 21-field generalized Fermat grid."""

from bisect import bisect_right
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from flint import arb, ctx, fmpz

from gfn_dither_columns_ptx import ROOT, RUNTIME, kernel_bodies
from gfn_five_sources import _replace
import gfn_midpoint_guard as guard
from gfn_warp_floor import PRODUCTS, rounded
from structure import progression_primes


N = 1 << 20
ORDER = 2*N//8
RATIO = 7620
MULTIPLIERS = (2176, 2224, 2240)


def inventory():
    primes = [q for q in reversed(progression_primes(ORDER, (1 << 31)-1)) if q > 1 << 30]
    literal = [q for q in range((1 << 31)-ORDER+1, 1 << 30, -ORDER) if fmpz(q).is_prime()]
    assert primes == literal and len(primes) == 389
    fixed = primes[:11]
    pools = [primes[119+i:149:2] for i in (0, 1)]
    assert len(set(fixed + pools[0] + pools[1])) == 41
    axes = [sorted(prod(group) for group in combinations(pool, 5))[201:2801] for pool in pools]
    assert all(len(set(axis)) == len(axis) == 2600 for axis in axes)
    print("Distinct radices", prod(map(len, axes)))
    for index in (0, -1):
        odd = prod(axis[index] for axis in axes)
        radix = odd << 10
        assert radix % 3 and 317 <= radix.bit_length() <= 318
        assert odd.bit_length() <= 20*N and (odd**2).bit_length() <= 316*N
        assert prod(fixed) > 10953*1024*radix
        with ctx.workprec(160):
            # C^N < C^N+1 < (C+1)^N
            logs = [(N*arb(r).log()/arb(10).log()).floor().unique_fmpz() for r in (radix, radix+1)]
            assert logs[0] is not None and logs[0] == logs[1] and logs[0] >= 100_000_000
        with localcontext() as context:
            context.prec = 45
            digits = int(N*Decimal(radix).log10())+1
            assert digits == int(logs[0])+1
        print("Digits, Q/C²", digits, round(prod(fixed)/(1024*radix), 8))
    return primes


def midpoint_risk(ratio, paired=False):
    """Halve the orbit count and the position count, keeping the span length."""
    count, fixed, mean, cap, variance = guard.moments(13, paired)
    assert guard.N == 2*N and count % 2 == 0
    threshold = guard.GUARD*ratio-fixed-N*mean-Fraction(1, 10**10)
    lower, upper = guard.positive_tail(count//2, cap, variance, threshold)
    # positive_tail includes the old union multiplier. Only the number of positions changes.
    assert guard.EVENTS == 2*guard.N*(N+683)
    return lower/2, upper/2


def mixed_axes(primes):
    """Freeze distinct axes by size and retain the components for the proof tree."""
    narrow = [q for q in primes if 7*q < 1 << 33]
    assert 5*narrow[23] >= 1 << 32 and narrow[0] < primes[34]
    common = prod(primes[:11])
    with ctx.workprec(480):
        threshold = (arb(10).log()*99_999_999/N).exp()
        low = int(threshold.ceil().unique_fmpz())
        assert arb(low-1) < threshold < arb(low)
        for paired, cutoff in ((False, 7601), (True, 7690)):
            assert midpoint_risk(cutoff-1, paired)[0] > guard.ball(guard.SPAN_RISK)
            assert midpoint_risk(cutoff, paired)[1] < guard.ball(guard.SPAN_RISK)
        risk = midpoint_risk(RATIO)[1]
        assert risk < guard.ball(guard.SPAN_RISK)
        print("Conditional span risk upper", float(risk))
    six = prod(narrow[:6])*prod(primes[:15])
    assert six < RATIO*low**2
    print("Six narrow maximum Q/C²", six/low**2)
    assert low.bit_length() >= 317
    # U = u^N xy, F = 2^(sN). Bound U² by 2^((4s-1)N+620) < min(F^4, C^N).
    assert len({d & -d for d in MULTIPLIERS}) == len(MULTIPLIERS)
    for d in MULTIPLIERS:
        s = (d & -d).bit_length()-1
        assert d % 3 and (d >> s)**2 < 1 << (4*s-1)
        assert 620 < N and 4*s < low.bit_length()-1
    axes = [sorted((prod(row), row) for row in combinations(pool, 5))[-2600:]
            for pool in (narrow[:24], primes[11:35])]
    assert all(len(dict(axis)) == 2600 and axis[-1][0] < 1 << 155 for axis in axes)
    return axes, low, common


def interval(axis, key, d, low, common):
    start = bisect_right(axis, (low-1)//(d*key))
    stop = bisect_right(axis, common//(RATIO*d*d*key))
    return start, max(start, stop)


def packed(rows):
    return b"".join(row.to_bytes(325, "little") for row in rows)


def transposed(rows):
    raw = np.frombuffer(packed(rows), dtype=np.uint8).reshape(len(rows), -1)
    bits = np.unpackbits(raw, axis=1, bitorder="little")
    return [int.from_bytes(row, "little")
            for row in np.packbits(bits.T, axis=1, bitorder="little")]


def census(x, y, masks):
    """Apply the ordinary finite prime screen and independently sample direct residues."""
    live = masks.copy()
    moduli = progression_primes(2*N, (1 << 32)-1)
    assert len(moduli) == 201 and all(fmpz(q).is_prime() for q in moduli)
    zeros = 0
    for q in moduli:
        hits = defaultdict(int)
        for i, a in enumerate(x):
            residue = pow(a, N, q)
            if residue:
                hits[residue] |= 1 << i
            else:
                zeros += 1
        for j, b in enumerate(y):
            if b % q:
                live[j] &= ~hits.get(-pow(b, -N, q) % q, 0)
            else:
                zeros += 1
    assert zeros > 0
    # One eligible position from each nonempty row, independent of its status.
    checked = removed = 0
    for j, mask in enumerate(masks):
        if not mask:
            continue
        first = (mask & -mask).bit_length()-1
        i = first+(j*137)%(mask.bit_length()-first)
        radix = x[i]*y[j]
        passes = all(pow(radix, N, q) != q-1 for q in moduli)
        assert passes == bool(live[j] & (1 << i))
        checked += 1
        removed += int(not passes)
    assert 0 < removed < checked
    count = sum(row.bit_count() for row in live)
    print("32-bit survivors, nonunit keys, direct checks, direct misses", count, zeros, checked, removed)
    print("Mask hash", sha256(packed(live)).hexdigest())
    estimate = Fraction(90*32*1000*count, 100*81773)
    print("Heuristic surviving jobs, exceeds 1.62M", float(estimate), estimate >= 1_620_000)
    return live


def endpoints(d, keys, columns, live):
    lower = min(key*columns[(row & -row).bit_length()-1] for key, row in zip(keys, live) if row)
    upper = max(key*columns[row.bit_length()-1] for key, row in zip(keys, live) if row)
    s = (d & -d).bit_length()-1
    plain = s*N-1
    limits = []
    with ctx.workprec(160):
        for radix in (lower, upper):
            assert radix % 3 and radix % d == 0 and radix//d < 1 << 310
            digits = (N*arb(radix).log()/arb(10).log()).floor().unique_fmpz()+1
            assert digits == (N*arb(radix+1).log()/arb(10).log()).floor().unique_fmpz()+1
            mixed = (N*arb(d >> s).log()+(N-2)*arb(radix//d).log())/arb(2).log()
            steps = int(mixed.floor().unique_fmpz())
            total = (N*arb(radix).log()-arb(2*(radix//d)**2).log())/arb(2).log()
            assert steps+plain == total.floor().unique_fmpz() and digits >= 100_000_000
            print("Multiplier, digits, mixed/plain squarings", d, digits, steps, plain)
            limits.append(steps)
    return limits[0], limits[1], plain


def compare_grids(primes):
    axes, low, common = mixed_axes(primes)
    x, y = [list(dict(axis)) for axis in axes]
    original = []
    for b in y:
        start, stop = interval(x, b, 2240, low, common)
        original.append((1 << stop)-(1 << start))
    assert sum(map(int.bit_count, original)) == 5_802_475
    baseline = census(x, [2240*b for b in y], original)
    assert sha256(packed(baseline)).hexdigest() == (
        "e8227fc1587d135f9063311621e9e9b2f1326095e2d8d2a5429b28d80f40f44f")
    raw, screened = transposed(original), transposed(baseline)
    assert sha256(packed(screened)).hexdigest() == (
        "8bde437a0ad9c3a58c0117ab74c44ad0f7b38a4fbc5d077bc72692ad3a51226e")

    keys, selected, masks = [], [], []
    for i, a in enumerate(x):
        choices = []
        for d in MULTIPLIERS:
            start, stop = interval(y, a, d, low, common)
            mask = (1 << stop)-(1 << start)
            if d == 2240:
                assert mask == raw[i]
            choices.append((stop-start, d, mask))
        count, d, mask = max(choices)
        assert count and count == mask.bit_count()
        keys.append(d*a)
        selected.append(d)
        masks.append(mask)
    assert Counter(selected) == {2176: 147, 2224: 1039, 2240: 1414}
    assert len(set(keys)) == 2600 and sum(map(int.bit_count, masks)) == 6_447_254
    live = census(y, keys, masks)
    assert all(screened[i] == live[i] for i, d in enumerate(selected) if d == 2240)
    assert sum(map(int.bit_count, live)) == 4_736_166
    # The independent replay sorted the physical keys d*x, whereas the proof
    # tree needs the rows indexed by the original x products.
    order = sorted(range(len(keys)), key=keys.__getitem__)
    for rows, expected in (
        (masks, "2ed987a4464236799a32056c9e6c61c8d5241931b9e16c3bf954573279b924d7"),
        (live, "329082e165fef2c9e2f0fe1fcc34091d839a6dc622966a144c109d45a364fb2b"),
    ):
        assert sha256(packed(rows[i] for i in order)).hexdigest() == expected
    phases = {}
    for d in MULTIPLIERS:
        rows = [i for i, value in enumerate(selected) if d == value]
        print("Multiplier, rows, raw, surviving", d, len(rows),
              sum(masks[i].bit_count() for i in rows), sum(live[i].bit_count() for i in rows))
        phases[d] = endpoints(d, [keys[i] for i in rows], y, [live[i] for i in rows])
    changed = [i for i, d in enumerate(selected) if d != 2240]
    for name, before, after in (("Added", masks, live), ("Dropped", raw, screened)):
        size = sum(before[i].bit_count() for i in changed)
        passed = sum(after[i].bit_count() for i in changed)
        print(name, size, passed, passed/size)
    highest = max(key*y[row.bit_length()-1] for key, row in zip(keys, live) if row)
    return axes, phases, live, highest


HOST = r"""
#include "gfn_dither_transform.cuh"
#include <array>
#include <cassert>
#include <cstdio>
#include <random>
using namespace dither_transform;

int reverse(int x, int bits) {
    int y = 0;
    for (int i=0; i<bits; ++i) y = 2*y+((x>>i)&1);
    return y;
}

int main() {
    std::mt19937 rng(2026122109);
    int checked = 0, bad_quotients = 0, bad_signs = 0;
    for (U q : std::vector<U>FIELDS) {
        U root = 1;
        for (U i=2; detail::power(root,16,q)!=q-1; ++i)
            root = detail::power(i,(q-1)/32,q);
        uint2 roots[16]{};
        for (int d=0; d<4; ++d) {
            for (int i=0; i<(1<<d); ++i) {
                const int exponent = (2*reverse(i,d)+1)<<(3-d);
                const U w = detail::power(root,exponent,q);
                roots[(1<<d)+i] = {w,U((W(w)<<32)/q)};
            }
        }
        for (int sample=0; sample<64; ++sample) {
            std::array<U,16> input, expected;
            const U edges[] = {0, 1, q/2, q-1, q, q+1, 2*q-2, 2*q-1};
            for (int i=0; i<16; ++i)
                input[i] = sample<8 ? edges[(i+sample)%8] : rng()%(2*q);
            for (int i=0; i<16; ++i) {
                const U point = detail::power(root,2*reverse(i,4)+1,q);
                W acc = 0;
                for (int j=15; j>=0; --j) acc = (acc*point+input[j])%q;
                expected[i] = U(acc);
            }
            auto x = input;
            detail::run<true,false,4,1>(x.data(),q,roots,1);
            for (int i=0; i<16; ++i) assert(x[i]<2*q && x[i]%q==expected[i]);
            detail::run<true,true,4,1>(x.data(),q,roots,1);
            for (int i=0; i<16; ++i) {
                assert(x[i]<2*q && x[i]%q==(16*W(input[i]))%q);
                ++checked;
            }
            const uint2 original = roots[1];
            for (int bad=0; bad<2; ++bad) {
                const U neg = q-original.x;
                roots[1] = bad ? uint2{neg,U((W(neg)<<32)/q)} : uint2{original.x,0};
                x = input;
                detail::run<true,false,4,1>(x.data(),q,roots,1);
                for (int i=0; i<16; ++i)
                    if (x[i]%q!=expected[i]) ++(bad ? bad_signs : bad_quotients);
            }
            roots[1] = original;
        }
    }
    assert(checked==41*64*16 && bad_quotients>0 && bad_signs>0);
    std::printf("Round-trip positions, quotient and sign mismatches %d %d %d\n",
                checked,bad_quotients,bad_signs);
}
"""


def arithmetic(folder, primes):
    unit = HOST.replace("FIELDS", "{"+",".join(map(str, primes))+"}")
    binary = folder/"tiles"
    run(["clang++", "-std=c++17", "-O2", "-fsanitize=undefined", "-fno-sanitize-recover=all",
         "-I", ROOT, "-x", "c++", "-", "-o", binary], input=unit, text=True, check=True, timeout=25)
    run([binary], check=True, timeout=10)


def tile(variant, inverse, levels):
    """Constant unrolling keeps all three register tiles on the same interfaces."""
    wide = variant == "wide"
    data = "U" if wide else "S"
    code = [f'extern "C" __global__ void {variant}_{int(inverse)}_{levels}(',
            f'    {data}* dst, const {data}* src, const uint2* table, {data} q) {{',
            f'    {data} x[16];', '    #pragma unroll',
            '    for (int i=0; i<16; ++i) x[i]=src[i];']
    for step in range(levels):
        depth = levels-1-step if inverse else step
        half = 8 >> depth
        cheap = "true" if step % 2 == int(variant == "full") else "false"
        for group in range(1 << depth):
            slot = (1 << depth)+group
            code.append(f"    const uint2 w{slot} = table[{slot}];")
            for i in range(2*group*half, (2*group+1)*half):
                args = f"x[{i}],x[{i+half}]"
                if wide:
                    mode = "true" if inverse else "false"
                    expr = f"dither_transform::detail::butterfly<true,{mode}>({args},w{slot},q)"
                else:
                    weight = f"Root{{S(w{slot}.x),S(w{slot}.y)}}"
                    if inverse:
                        expr = f"join<false>({args},{weight},q,false,true,{cheap})"
                    else:
                        expr = f"split({args},{weight},q,false,{cheap})"
                code.append(f"    {expr};")
    code.extend(["    #pragma unroll", "    for (int i=0; i<16; ++i) dst[i]=x[i];", "}"])
    return "\n".join(code)


def compiler(folder):
    # Compiling the unsigned helper as a 64-bit expression can emit cvt + mul.lo.s64.
    # Request the actual high-half operation on both sides of the comparison.
    runtime = _replace(RUNTIME, "return ((uint64_t)x*y)>>32;",
                       'unsigned z; asm("mul.hi.u32 %0, %1, %2;" : "=r"(z) : "r"(x), "r"(y)); return z;')
    (folder/"cuda_runtime.h").write_text(runtime)
    (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
    source = """#include <cuda_runtime.h>
#include <gfn_oriented.cuh>
#include <gfn_dither_transform.cuh>
using namespace oriented;
#define PAIR_INLINE __device__ __forceinline__
""" + PRODUCTS
    variants = ("wide", "cheap", "full")
    source += "\n".join(tile(v, inv, depth) for v in variants for inv in (False, True)
                        for depth in range(1, 5))
    results = {}
    for name, _, counts in kernel_bodies(folder, source):
        if name.startswith("_ZN16dither_transform"):
            continue  # The included header also instantiates its full square.
        v, inv, levels = name.split("_")
        # Ignore copies, data movement and the return in this arithmetic comparison.
        ops = {op: n for op, n in counts.items()
               if not op.startswith(("ld.", "st.", "ret", "mov.", "cvta.", "cvt.u32.u64"))}
        assert not any(op.startswith("bra") for op in ops)
        assert counts["ld.global.b32"] == 16+2*((1 << int(levels))-1)
        assert counts["st.global.b32"] == 16
        low = sum(n for op, n in ops.items() if op.startswith(("mul.lo.", "mad.lo.")))
        high = sum(n for op, n in ops.items() if op.startswith(("mul.hi.", "mad.hi.")))
        assert high == 8*int(levels) and not counts["mul.lo.s64"]
        # Charge the narrowing on the quotient root in a separate sensitivity.
        copies = counts["cvt.u32.u64"]
        assert copies == ((1 << int(levels))-1 if v == "wide" else 0)
        results[v, int(inv), int(levels)] = sum(ops.values()), low, high, copies
    assert len(results) == 24
    for v in variants:
        for inv in (0, 1):
            print(v, "inverse" if inv else "forward", "sites/low/high/copies",
                  *(results[v, inv, depth] for depth in range(1, 5)))
    for metric, label in enumerate(("Arithmetic", "Low products", "High products", "Root copies")):
        totals = {}
        for v in variants:
            fields, tail = (21, 1) if v == "wide" else (22, 2)
            totals[v] = fields*sum(4*results[v, i, 4][metric]+results[v, i, tail][metric]
                                   for i in (0, 1))*(N//16)
        print(label, totals)
        if metric == 0:
            print("Wide arithmetic increase %", 100*(totals["wide"]/totals["cheap"]-1))
            assert totals["cheap"] == totals["full"] == 22*N*18*39//4
            assert totals["wide"] == 21*N*17*11
        for variant in ("cheap", "full"):
            mixed = 16*(totals["wide"]//21)
            mixed += 5*sum(4*results[variant, i, 4][metric]+results[variant, i, 1][metric]
                           for i in (0, 1))*(N//16)
            print("Mixed", label, variant, mixed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with TemporaryDirectory() as tmp:
        primes = inventory()
        arithmetic(Path(tmp), primes[:11]+primes[119:149])
        compiler(Path(tmp))
        compare_grids(primes)
