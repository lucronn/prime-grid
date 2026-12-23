"""Replay the shift-48 CRT retile with the archived GMP controls on one CPU."""

from fractions import Fraction
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_bases import carry
from gfn_clipped import HIGH, LOW, SHIFT, axes, divider
from gfn_rectangle_carry import EXTRA, comparisons, replace, replay

STARTS = (0, 24, 48, 75, 102, 129)
MASK = (1 << 27)-1


def columns(value, starts=STARTS):
    return [(value >> start) % (1 << (end-start))
            for start, end in zip(starts, starts[1:]+(192,), strict=True)]


def bias(d):
    b = d << SHIFT
    return (b*b+b)//2 + EXTRA*b*b


def radix(d):
    square = d*d
    partial = (square >> 7) + ((square & 511) << 18)
    words = [0, 1 << 23, (d >> 1) & MASK, (d >> 28)+((square & 127) << 20),
             partial & MASK, (square >> 9)+(partial >> 27)]
    assert words == columns(bias(d)) and square < 1 << 63 and partial < 1 << 64
    constants = [f"constexpr int64_t bias{start} = {word}LL;"
                 for start, word in zip(STARTS[1:], words[1:], strict=True)]
    return "\n".join(["#pragma once", "#include <stdint.h>", "namespace quartet_radix {",
                      f"constexpr uint32_t D = {d}u;", *constants, "}"])


def signed_edges(d):
    b = d << SHIFT
    half = d//2
    outcomes = [0, 0, 0]
    bad_sums = 0
    for high in (-2*half, -half-1, -half, -half+1, 0, half-1, half, half+1, 2*half):
        for low in (-(1 << 48), -(1 << 47)-1, -(1 << 47), -1, 0, 1, 1 << 47, (1 << 48)-2):
            value = (high << SHIFT)+low
            rounded = high+((low+(1 << 47)) >> SHIFT)
            correction = int(rounded > half)-int(rounded < -half)
            assert correction == (value+b//2)//b
            outcomes[correction+1] += 1
            bad_sums += not -(1 << 31) <= high < 1 << 31
    assert min(outcomes) > 0 and bad_sums > 0
    print("D, negative/zero/positive, wide sums beyond int32", d, outcomes, bad_sums)


def bounds(lazy):
    fields = carry.LAZY if lazy else carry.REF
    modulus = prod(fields)
    qwords = columns(modulus)
    rows = [columns(modulus//q) for q in fields]
    assert all(max(row) < 1 << 32 for row in rows)
    divisor = 2 if lazy else 1
    offset = EXTRA+int(lazy)
    smallest = LOW << SHIFT
    largest = HIGH << SHIFT
    bound = largest//divisor+offset
    load = Fraction(carry.N*bound**2*(1 if lazy else 3), modulus)
    divisor_top = modulus >> 165
    error = (7+Fraction(sum(fields), 1 << 36))/divisor_top
    assert load+error < (1 if lazy else Fraction(1, 2))
    assert 2*bound < prod(fields[:3]) and bound < 1 << 80
    scaled = 3*carry.N*(Fraction(1, divisor)+Fraction(offset, smallest))**2
    radius = scaled+Fraction(1, 2)+Fraction(1, 2*smallest)
    assert radius < EXTRA and (radius+EXTRA)*HIGH < 1 << (156-2*SHIFT)
    assert radius+EXTRA < 1 << (75-SHIFT)
    assert (HIGH+1)//2+1 < 1 << 31 and HIGH > 1 << 31
    for q in fields:
        r1, r2, r3 = (pow(2, 32*i, q) for i in (1, 2, 3))
        z = ((1 << 32)-1)*(r1+r2)+((1 << 17)-1)*r3+q-((r3 << 16) % q)
        assert z < 1 << 64 and (z >> 32)+q < 1 << 32 and (z >> 32) < 2*q
    additions = (0, 1 << 23, MASK, MASK, MASK, bias(HIGH) >> 129)
    scale = 3 if lazy else 1
    lo = hi = peak = 0
    for j, width in enumerate((24, 24, 27, 27, 27, 27)):
        total = sum((q-1)*row[j] for q, row in zip(fields, rows, strict=True))
        low = -6*qwords[j]*scale+lo
        high = total*scale+additions[j]+hi
        peak = max(peak, -low, high)
        assert peak < 1 << 63
        lo, hi = low >> width, high >> width
    assert (total >> 36) + divisor_top < 1 << 32
    # Reconstruct coefficient one and try the stale top shift as a negative control.
    weights = [pow(modulus//q, -1, q) for q in fields]
    top = sum(t*row[-1] for t, row in zip(weights, rows, strict=True))
    h = (sum(t*(modulus//q) for t, q in zip(weights, fields, strict=True))-1)//modulus

    def estimate(bits):
        truncated = top >> bits
        if lazy:
            odd = h % 2
            return 2*((truncated+(1-odd)*divisor_top)//(2*divisor_top))+odd
        return (truncated+divisor_top//2)//divisor_top

    assert estimate(36) == h != estimate(32)
    print("Lazy" if lazy else "Wide", "load, error, top bound, signed peak, third, hi, h, stale",
          float(load), float(error), total, peak, int(radius), (bound+(1 << 64)-1) >> 64,
          h, estimate(32))
    return rows, qwords


DIVISION = """
__device__ __forceinline__ U divide27(U& r, U x) {
    constexpr U reciprocal = U((W(1) << 61)/D);
    const U q = __umulhi(r >> 2, reciprocal);
    const U rem = (r << 27) + x - q*D;
    r = rem < D ? rem : rem-D;
    return q + U(rem >= D);
}
"""

SPLIT = """
    U r = U(x5 >> 27);
    const U q3 = divide27(r, U(x5) & mask27);
    const U q2 = divide27(r, U(x4) & mask27);
    const U q1 = divide27(r, U(x3) & mask27);
    const U q0 = divide27(r, U(x2) & mask27);
    U s = (q3 << 6) | (q2 >> 21);
    const U last = divide27(s, ((q2 << 6) & mask27) | (q1 >> 21));
    const I first = ((x1 & mask24) << 24) + (x0 & mask24);
    const I second = (I(q1 & ((1u<<21)-1)) << 27) + q0;
    return {{first - (I(1)<<47), S(I(r)-D/2)},
            {second - (I(1)<<47), S(I(s)-D/2)},
            S(last)-(1<<24)};
"""


def retile(lazy, starts, rows, qwords, division, split, *, low_bias=False):
    """Rebuild six lift columns and pack the signed digits at bit 48."""
    name = "quartet_lazy_carry.cuh" if lazy else "quartet_carry.cuh"
    source = (carry.HERE/name).read_text()
    assert source == (carry.PROJECT/name).read_text()
    source = source.split("inline void carry_")[0]
    start = source.index("// Divide r*")
    source = source[:start] + division + source[source.index("struct Digit"):]
    start = source.index("    // Columns")
    end = source.index("\n}", source.index("const I x5 ="))
    h = source[source.index("    const I h ="):].splitlines()[0]
    h = replace(h, "top >> 32", f"top >> {165-starts[-1]}")
    sums = ["t.sum("+", ".join(str(row[k]) for row in rows)+")" for k in range(6)]
    lines = [f"    const I top = {sums[-1]};", h]
    for k, offset in enumerate(starts):
        summation = "top" if k == 5 else sums[k]
        scale = "a*" if lazy else ""
        expr = f"{scale}({summation} - h*{qwords[k]}LL)"
        if k == 0 and low_bias:
            expr += " + quartet_radix::bias0"
        if k:
            width = offset-starts[k-1]
            expr += f" + quartet_radix::bias{offset} + (x{k-1} >> {width})"
        lines.append(f"    const I x{k} = {expr};")
    source = source[:start] + "\n".join(lines) + split + source[end:]
    source = replace(source, "S high = parts.first.high", "I high = I(parts.first.high)")
    source = replace(source, "S(low >> 53)", "(low >> 48)")
    source = replace(source, "0x1fffffu) | (U(high) << 21)", "0xffffu) | (U(high) << 16)")
    source = replace(source, "const S hi = high >> 11;", "const S hi = S(high >> 16);")
    return source


def header(lazy):
    rows, qwords = bounds(lazy)
    source = retile(lazy, STARTS, rows, qwords, DIVISION, SPLIT).replace("2^53", "2^48")
    source = replace(source, "constexpr U mask26 = (1u << 26)-1;", "constexpr U mask24 = (1u << 24)-1;")
    if lazy:
        source = replace(source, "const S rounded = high + S((low+(I(1)<<52)) >> 53);",
                         "const I rounded = high + ((low+(I(1)<<47)) >> 48);")
        source = replace(source, "high -= c*S(D);", "high -= I(c)*D;")
    assert source.count("divide27(") == 6 and "S high;" in source
    return source


def main():
    left, right = axes()
    inputs = [2_468_413_385, left[len(left)//2]*right[len(right)//2], 2_911_999_925]
    assert all(LOW <= d <= HIGH and d % 2 and d % 3 for d in inputs)
    divider()
    for d in inputs:
        signed_edges(d)
    wide, lazy = header(False), header(True)
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        replay(folder, inputs, wide, lazy, SHIFT, radix)
        comparisons(folder, inputs, wide, SHIFT, radix)


if __name__ == "__main__":
    main()
