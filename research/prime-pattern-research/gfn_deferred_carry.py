"""Defer quotient corrections and transfer the lazy excess into the outgoing carry."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

import gfn_doubled_carry as packed
from gfn_doubled_order import HIGH, LOW
from gfn_rectangle_carry import EXTRA, reference, replace, replay


WIDTH = 28
LIMB = 1 << WIDTH
MASK = LIMB-1
WORD = 1 << 64


def bounds():
    loss = Fraction(2**60, LOW**2)+Fraction(1, 8)
    rem = Fraction(9*HIGH**2, 8)+2**60
    high = Fraction(5*HIGH**2, 8)+2**60
    assert loss < Fraction(1, 4) and rem < WORD
    assert high+2**32 < 2**63
    assert (WORD-1)*LIMB//LOW**2 < 2*LIMB
    # Inserting the excess bit in the second low part keeps the pair below 3R/2.
    assert 2*loss+Fraction(1, LOW**2 << 16) < Fraction(1, 2)
    print("Loss ceiling, raw/word, centered high fraction", float(loss), float(rem/WORD), float(high/WORD))


def header(lazy):
    division = replace(packed.DIVISION, "__device__ __forceinline__ U divide28",
                       "template<bool correct>\n__device__ __forceinline__ U divide28")
    division = replace(division, "    r = rem < s ? rem : rem-s;", """    if constexpr (!correct) {
        r = rem;
        return q;
    }
    r = rem < s ? rem : rem-s;""")
    final = "false" if lazy else "true"
    split = f"""
    W r = W(x5);
    const U q3 = divide28<false>(r, U(x4) & mask28);
    const U q2 = divide28<false>(r, U(x3) & mask28);
    const U q1 = divide28<false>(r, U(x2) & mask28);
    const U q0 = divide28<{final}>(r, U(x1) & mask28);
    const W tail = (W(q1) << 28) + q0;
    W s = (W(q3) << 40) + (W(q2) << 12) + (tail >> 44);
    const U last = divide28<{final}>(s, U(tail >> 16) & mask28);
"""
    recenter = packed.RECENTER
    if lazy:
        split += """
    const S excess = S(r >= quartet_radix::square);
    return {{digit_low(r, U(x0) & mask16), digit_high(r)},
            {digit_low(s, q0 & mask16) + excess, digit_high(s)},
            S(last)-(1<<24), excess};
"""
        recenter = replace(recenter, "correction[lane] = c;", "correction[lane] = c - parts.excess;")
    else:
        split += packed.SPLIT[packed.SPLIT.index("    return"):]
    source = packed.header(lazy, division=division, split=split, recenter=recenter)
    if lazy:
        source = replace(source, "    S third;\n};", "    S third;\n    S excess;\n};")
    return source


def normalized_reference(path, shift, radix_expression):
    code = reference(path, shift, radix_expression)
    if path != "lazy-carry/host.cpp":
        return code
    code = replace(code, "unsigned above=0, moves=0;", "unsigned above=0, moves=0, first=0, second=0;")
    start = code.index("        if(ref.first!=decode(got.first)")
    stop = code.index("        assert(abs(ref.first)", start)
    # The expected GMP output array, its recentering and the final comparisons
    # are untouched. Check the carry decomposition up to the two explicit offsets.
    code = code[:start]+"""        const int e=got.excess, f=decode(got.second)>=B/2;
        assert(e==0 || e==1);
        assert(ref.first==decode(got.first)-e*B);
        assert(ref.second==decode(got.second)-f*B);
        assert(ref.third==got.third+f);
        first+=e;
        second+=f;
"""+code[stop:]
    return replace(code, "    for(blockIdx.x=0;", """    assert(first>0 && first<num && second>0 && second<num);
    for(blockIdx.x=0;""")


def raw_step(r, chunk, square):
    q = ((r >> 32)*((1 << 95)//square)) >> 35
    rem = r*LIMB+chunk-q*square
    assert 0 <= q < 2*LIMB and 0 <= rem < WORD
    return q, rem


def raw_split(value, d):
    square = d*d
    base = square << 16
    biased = value+packed.bias(d)
    assert 0 <= biased < 2**184
    r = biased >> 128
    limbs = []
    for offset in (100, 72, 44, 16):
        q, r = raw_step(r, (biased >> offset) & MASK, square)
        limbs.append(q)
    q3, q2, q1, q0 = limbs
    quotient = sum(v << (WIDTH*i) for i, v in enumerate(reversed(limbs)))
    tail = (q1 << 28)+q0
    s = (q3 << 40)+(q2 << 12)+(tail >> 44)
    assert s == quotient >> 44 and s < WORD
    last, s = raw_step(s, (tail >> 16) & MASK, square)
    u = (r << 16)+(biased & 65535)-base//2
    v = (s << 16)+(q0 & 65535)-base//2
    w = last-EXTRA
    assert u+base*v+base**2*w == value
    assert -base//2 <= u < 3*base//4 and -base//2 <= v < 3*base//4
    return u, v, w, limbs


def centered(value, base):
    q, u = divmod(value+base//2, base)
    w, v = divmod(q+base//2, base)
    return u-base//2, v-base//2, w


def emit(parts, base, *, lazy=True):
    """Signed negacyclic predecessor, once for the digit, twice for the last term."""
    def previous(values, distance):
        return [-x for x in values[-distance:]]+values[:-distance]

    u, v, w, excess = map(list, zip(*parts, strict=True))
    z = [a+b for a, b in zip(u, previous(v, 1), strict=True)]
    corrections = [(a+base//2)//base if lazy else 0 for a in z]
    assert all(abs(c) <= 1 for c in corrections)
    outgoing = [c-e for c, e in zip(corrections, excess, strict=True)]
    assert all(abs(c) <= 1 for c in outgoing)
    return [a-c*base+b+t for a, c, b, t in
            zip(z, corrections, previous(w, 2), previous(outgoing, 1), strict=True)]


def square_ring(digits, multiplier):
    n = len(digits)
    out = [0]*n
    for i, a in enumerate(digits):
        for j, b in enumerate(digits):
            wrap, k = divmod(i+j, n)
            out[k] += (-1 if wrap else 1)*multiplier*a*b
    return out


def represented(digits, base):
    value = 0
    for x in reversed(digits):
        value = value*base+x
    return value % (base**len(digits)+1)


def ring(d, rng):
    base = d*d << 16
    bound = base//2+EXTRA+1
    inputs = [rng.randrange(-bound, bound+1) for _ in range(16)]
    inputs[:4] = [bound, -bound, base//2, -base//2]
    flags = [0]*4
    for step in range(16):
        multiplier = (3, 1)[step % 2]
        coeffs = square_ring(inputs, multiplier)
        canonical = []
        deferred = []
        for value in coeffs:
            a, b, c = centered(value, base)
            u, v, w, _ = raw_split(value, d)
            e = int(u >= base//2)
            f = int(v+e >= base//2)
            flags[2*e+f] += 1
            assert (u-e*base, v+e-f*base, w+f) == (a, b, c)
            canonical.append((a, b, c, 0))
            deferred.append((u, v+e, w, e))
        digits = emit(deferred, base)
        assert digits == emit(canonical, base)
        assert max(map(abs, digits)) <= bound
        assert represented(digits, base) == multiplier*represented(inputs, base)**2 % (base**16+1)
        inputs = digits
    print("D, recurrent flag counts", d, flags)


def controls():
    d = packed.INPUTS[0]
    base = d*d << 16
    *_, limbs = raw_split(0, d)
    q3, q2, q1, _ = limbs
    stale = (q3 << 40) | (q2 << 12) | (q1 >> 16)
    assert stale != (q3 << 40)+(q2 << 12)+(q1 >> 16)
    print("OR control at zero, limbs, stale prefix", limbs, stale)
    regular = square_ring([3*base//4, 1, 0, 0], 1)
    raw = [(*raw_split(c, d)[:3], 0) for c in regular]
    bad = emit(raw, base, lazy=False)
    assert bad[1] == 17*base//16 > base+EXTRA
    print("Ordinary overflow, digit / (R/16)", bad[1]//(base//16))
    for d in packed.INPUTS:
        base = d*d << 16
        coeffs = square_ring([0, 1, 1]+[0]*12+[base//4], 1)
        raw = [(*raw_split(c, d)[:3], 0) for c in coeffs]
        canonical = [(*centered(c, base), 0) for c in coeffs]
        old = emit(canonical, base)
        wrong = emit(raw, base)
        assert old != wrong and represented(old, base) == represented(wrong, base)
        changed = [(i, a-b) for i, (a, b) in enumerate(zip(wrong, old, strict=True)) if a != b]
        assert changed == [(1, base), (2, -1)]
        # At this exact boundary the extra one in the second low part matters.
        digits = [0, base//4, 0, 0, base//2, 0, 0, base//2+1]
        value = square_ring(digits, 1)[0]
        assert value == -(base**2+base)//2
        u, v, w, _ = raw_split(value, d)
        assert (u, v, w) == (base//2, base//2-1, -1)
    print("Omitted lazy flag, all four radices, digit 1 changes by R, digit 2 by -1")


def formal():
    # Three positions cover both negative wraps and an ordinary interior.
    base = 64
    canonical = [(-32, -31, -1, 0), (-17, -18, 0, 0), (-19, -24, 1, 0)]
    expected = emit(canonical, base)
    count = 0
    for bits in product((0, 1), repeat=6):
        stored = []
        for i, (u, v, w, _) in enumerate(canonical):
            e, f = bits[2*i:2*i+2]
            stored.append((u+e*base, v+f*base, w-f, e))
        assert emit(stored, base) == expected
        count += len(stored)
    print("Formal wrap and flag controls", count)


def main():
    bounds()
    formal()
    controls()
    rng = Random(20261221473)
    for d in packed.INPUTS:
        ring(d, rng)
    wide, lazy = header(False), header(True)
    with TemporaryDirectory() as temp:
        replay(Path(temp), packed.INPUTS, wide, lazy, packed.SHIFT, packed.radix,
               radix_expression="(Z(D)*D)<<16", make_reference=normalized_reference)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    main()
