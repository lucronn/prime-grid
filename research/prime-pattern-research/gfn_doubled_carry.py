"""Replay direct S=D² division for packed 2^23 generalized Fermat arithmetic."""

from fractions import Fraction
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_bridge as bridge
from gfn_bases import carry
from gfn_clipped_carry import columns, retile
from gfn_doubled_order import HIGH, LOW
from gfn_rectangle_carry import EXTRA, compare_radix, replace, replay


STARTS = (0, 16, 44, 72, 100, 128)
INPUTS = (3_256_033_660, 65_531*51_823, 65_536*53_248, 3_536_515_882)
SHIFT = 48
MASK = (1 << SHIFT)-1


def bias(d):
    square = d*d
    return (square << 15)+(square**2 << 31)+(square**2 << 56)


def radix(d):
    base = (d << 8)**2
    square = d*d
    assert bias(d) == (base+base**2)//2+EXTRA*base**2
    words = columns(bias(d), STARTS)
    assert words[0] == (d % 2) << 15
    parts = dict(halfHi=(base//2) >> SHIFT, halfLo=(base//2) & MASK,
                 radixHi=base >> SHIFT, radixLo=base & MASK,
                 high32=base >> 32, low32=base % (1 << 32))
    for name, limit in (("regular", base+EXTRA), ("lazy", base//2+EXTRA+1)):
        parts[name+"Hi"], parts[name+"Lo"] = divmod(limit, 1 << 32)
    constants = [f"constexpr int64_t {key} = {value}LL;" for key, value in parts.items()]
    constants.extend(f"constexpr int64_t bias{start} = {word}LL;"
                     for start, word in zip(STARTS, words, strict=True))
    return "\n".join(["#pragma once", "#include <stdint.h>", "namespace quartet_radix {",
                      f"constexpr uint32_t D = {d}u;", f"constexpr uint64_t square = {square}ULL;",
                      f"constexpr uint32_t reciprocal = {(1 << 95)//square}u;", *constants, "}"])


def bounds(lazy):
    fields = carry.LAZY if lazy else carry.REF
    modulus = prod(fields)
    rows = [columns(modulus//q, STARTS) for q in fields]
    qwords = columns(modulus, STARTS)
    assert all(max(row) < 2**32 for row in rows)
    smallest, largest = (LOW << 8)**2, (HIGH << 8)**2
    divisor = 2 if lazy else 1
    offset = EXTRA+int(lazy)
    limit = largest//divisor+offset
    load = Fraction(carry.N*limit**2*(1 if lazy else 3), modulus)
    divisor_top = modulus >> 165
    error = (7+Fraction(sum(fields), 2**37))/divisor_top
    assert load+error < (1 if lazy else Fraction(1, 2))
    assert 2*limit < prod(fields[:3]) and limit < 2**80
    scaled = 3*carry.N*(Fraction(1, divisor)+Fraction(offset, smallest))**2
    radius = scaled+Fraction(1, 2)+Fraction(1, 2*smallest)
    assert radius < EXTRA and (radius+EXTRA)*largest**2 < 2**184
    assert (radius+EXTRA)*largest < 2**105
    assert 2**63 < LOW**2 <= HIGH**2 < 2**64
    assert (HIGH**2 >> 33)+1 < 2**31
    assert 3*(1 << SHIFT)+EXTRA+1 < 2**50
    assert 2*(smallest+EXTRA) < 3*(smallest-1)
    # The original encoder and its two conditional subtractions stay valid.
    for q in fields:
        r1, r2, r3 = (pow(2, 32*i, q) for i in (1, 2, 3))
        z = (2**32-1)*(r1+r2)+(2**17-1)*r3+q-((r3 << 16) % q)
        assert z < 2**64 and (z >> 32)+q < 2**32 and (z >> 32) < 2*q
    additions = [1 << 15]+[2**28-1]*4+[bias(HIGH) >> 128]
    scale = 3 if lazy else 1
    lo = hi = peak = 0
    for j, width in enumerate((16, 28, 28, 28, 28, 28)):
        total = sum((q-1)*row[j] for q, row in zip(fields, rows, strict=True))
        low = -6*qwords[j]*scale+lo
        high = total*scale+additions[j]+hi
        peak = max(peak, -low, high)
        assert peak < 2**63
        lo, hi = low >> width, high >> width
    assert (total >> 37)+divisor_top < 2**32
    print("Lazy" if lazy else "Wide", "load, error, top, peak, third, signed limb",
          float(load), float(error), total, peak, int(radius), (limit+2**64-1) >> 64)
    return rows, qwords


def divide(r, x, square, bits):
    """Model the low 64 bits retained by unsigned device arithmetic."""
    scale = (1 << 95)//square
    estimate = ((r >> 32)*scale) >> (63-bits)
    rem = ((r << bits)+x-estimate*square) % (1 << 64)
    fix = int(rem >= square)
    return estimate+fix, rem-fix*square, fix


def controls():
    for width in (28, 29):
        loss = Fraction(1 << (32+width), LOW**2)+Fraction(HIGH**2, 1 << (95-width))
        peak = HIGH**2+(1 << (32+width))+Fraction(HIGH**4, 1 << (95-width))
        assert loss < 1 and peak < 2**64
        changes = [0, 0]
        for d in (LOW, *INPUTS, HIGH):
            square = d*d
            assert (1 << 95)//square < 2**32
            base = 1 << width
            for q in (0, 1, 2, base//2-1, base//2, base-2, base-1, base):
                for delta in (-1, 0, 1):
                    m = q*square+delta
                    if not 0 <= m < base*square:
                        continue
                    digit, remainder, fix = divide(*divmod(m, base), square, width)
                    assert (digit, remainder) == divmod(m, square)
                    changes[fix] += 1
        assert min(changes) > 0
        print("Width, loss ceiling, raw rem / 2^64, corrections", width, float(loss),
              float(peak/(1 << 64)), changes)
    d = 68_299*51_779
    r, x = 12_506_506_318_510_555_135, (1 << 30)-1
    assert LOW <= d <= HIGH and r < d*d
    wrong = divide(r, x, d*d, 30)[:2]
    exact = divmod((r << 30)+x, d*d)
    assert wrong != exact
    print("Unsafe width 30, D, returned, exact", d, wrong, exact)


def boundaries(d):
    base = d*d << 16
    high, low = divmod(base//2, 1 << SHIFT)
    corrections = [0, 0, 0]
    wide_sums = 0
    for sign in (-1, 1):
        for a in (0, 1, base//2-1, base//2, base//2+1, base-2, base-1):
            for b in (0, 1, base//2-1, base//2, base//2+1, base-2, base-1):
                h = (a >> SHIFT)-high+sign*((b >> SHIFT)-high)
                l = (a & MASK)-low+sign*((b & MASK)-low)
                value = (a-base//2)+sign*(b-base//2)
                assert (h << SHIFT)+l == value
                c = int(h+((l-low) >> SHIFT) >= high)-int(h+((l+low) >> SHIFT) < -high)
                assert c == (value+base//2)//base
                corrections[c+1] += 1
                wide_sums += not -(1 << 31) <= h < 1 << 31
                assert -base//2 <= value-c*base < base//2
    assert min(corrections) > 0 and wide_sums > 0
    if d % 2:
        # The biased residue must represent zero after both digit biases are removed.
        assert (bias(d)-(1 << 15)) % base != base//2
        # A correct carry of one from the pair (R, -1) must compare equal to zero.
        assert base % (1 << 32) != 0
    print("D, recenter counts, high overflows, bridge low", d, corrections, wide_sums, base % 2**32)


DIVISION = """
// Divide r*2^28+x by the packed square. Retain the low word of the subtraction.
constexpr U mask28 = (1u << 28)-1;
constexpr U mask16 = (1u << 16)-1;

__device__ __forceinline__ U divide28(W& r, U x) {
    constexpr W s = quartet_radix::square;
    const U q = __umulhi(U(r >> 32), quartet_radix::reciprocal) >> 3;
    const W product = W(q)*U(s) + (W(q*U(s >> 32)) << 32);
    const W rem = (r << 28) + x - product;
    r = rem < s ? rem : rem-s;
    return q + U(rem >= s);
}

__device__ __forceinline__ I digit_low(W remainder, U low) {
    return ((I(U(remainder)) << 16) | low) - quartet_radix::halfLo;
}

__device__ __forceinline__ S digit_high(W remainder) {
    return S(I(remainder >> 32) - quartet_radix::halfHi);
}
"""

SPLIT = """
    W r = W(x5);
    const U q3 = divide28(r, U(x4) & mask28);
    const U q2 = divide28(r, U(x3) & mask28);
    const U q1 = divide28(r, U(x2) & mask28);
    const U q0 = divide28(r, U(x1) & mask28);
    W s = (W(q3) << 40) | (W(q2) << 12) | (q1 >> 16);
    const U last = divide28(s, ((q1 << 12) & mask28) | (q0 >> 16));
    return {{digit_low(r, U(x0) & mask16), digit_high(r)},
            {digit_low(s, q0 & mask16), digit_high(s)},
            S(last)-(1<<24)};
"""

RECENTER = """    constexpr I halfLo = quartet_radix::halfLo;
    constexpr I halfHi = quartet_radix::halfHi;
    const S c = S(high + ((low-halfLo) >> 48) >= halfHi)
              - S(high + ((low+halfLo) >> 48) < -halfHi);
    correction[lane] = c;
    high -= I(c)*quartet_radix::radixHi;
    low -= I(c)*quartet_radix::radixLo;"""


def header(lazy, *, division=DIVISION, split=SPLIT, recenter=RECENTER):
    rows, qwords = bounds(lazy)
    source = retile(lazy, STARTS, rows, qwords, division, split, low_bias=True)
    source = source.replace("D * 2^53", "D^2 * 2^16").replace("D*2^53", "D^2*2^16")
    if lazy:
        start = source.index("    const S rounded")
        end = source.index("\n", source.index("high -= c*S(D);"))
        source = source[:start]+recenter+source[end:]
    assert source.count("divide28") == 6 and "top >> 37" in source
    return source


def bridge_source():
    code = (bridge.HERE/"gfn_bridge.cuh").read_text()
    code = replace(code, "I(quartet_radix::D) << 21", "quartet_radix::high32")
    code = replace(code, "constexpr I limit = Small ? radix_high/2 : radix_high;",
                   "constexpr I limit = Small ? quartet_radix::lazyHi : quartet_radix::regularHi;")
    code = replace(code, "constexpr U extra = (1u << 24) + Small;",
                   "constexpr U extra = Small ? quartet_radix::lazyLo : quartet_radix::regularLo;")
    code = replace(code, "digit.high < -limit-1", "digit.high < -limit-I(extra != 0)")
    code = replace(code, "digit.high == -limit-1", "digit.high == -limit-I(extra != 0)")
    code = replace(code, "I(x.low)-y.low+current;", "I(x.low)-y.low+current-quartet_radix::low32*next;")
    return code


def main():
    controls()
    for d in INPUTS:
        assert LOW <= d <= HIGH and d % 3
        boundaries(d)
    wide, lazy = header(False), header(True)
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        replay(folder, INPUTS, wide, lazy, SHIFT, radix,
               radix_expression="(Z(D)*D)<<16")
        (folder/"quartet_carry.cuh").write_text(wide)
        (folder/"gfn_bridge.cuh").write_text(bridge_source())
        for d in INPUTS:
            (folder/"quartet_radix.h").write_text(radix(d))
            compare_radix(folder, d, (d << 8)**2, SHIFT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    main()
