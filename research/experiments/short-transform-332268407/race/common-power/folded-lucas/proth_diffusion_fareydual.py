"""Reorient a marked quadratic form and check complete slope classes of divisors."""

from functools import cache
from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_fareywall import HEIGHTS, halfspace, level_nodes, rows


def least(value, modulus):
    residue = value % modulus
    return min(residue, modulus-residue)


def bit(value):
    """Positions 0 through 7 are the absolute odd residues 1 through 15 modulo 32."""
    return 1 << (least(value, 32)//2)


def reversal(p, k):
    """Signs differ across one unimodular edge with both endpoint values odd."""
    result = {}
    radius = p << (2*k)
    rows = []
    for s in range(-isqrt(radius-1), isqrt(radius-1)+1):
        product = radius-s*s
        if product % 2:
            for a in range(1, product+1, 2):
                if product % a == 0:
                    rows.append((a, s, product//a))
    for e in range(0, 16, 2):
        for o in range(1, 16, 2):
            mask = 0
            for a, s, b in rows:
                mask ^= bit(a*o*o-2*s*e*o-b*e*e)
            result[e, o] = mask
    return result


def potential(p, k, a, e):
    """Endpoint correction in the normalized coordinates, as an eight-offset mask."""
    if k >= 3:
        return 0
    if k == 2:
        return 0xff if p == 1 and e % 8 == 4 else 0
    assert k == 1
    if p != 1:
        if e % 8 != 4:
            return 0
        return 0xff if p == 7 else 0x66
    if e % 8 == 4:
        return 0xc3
    if e % 8 == 0:
        return 0xff if a % 8 in (3, 5) else 0
    return 0xff if e % 16 in (6, 10) else 0


def diamonds():
    counts = 0
    for p in HEIGHTS:
        totals = []
        for k in range(1, 5):
            table = reversal(p, k)
            totals.append(sum(v.bit_count() for v in table.values()))
            if k == 4:
                assert not any(table.values())
            for a in range(1, 16, 2):
                for e in range(0, 16, 2):
                    for b in range(16):
                        for det in (-1, 1):
                            o = (e*b+det)*pow(a, -1, 16) % 16
                            end = (e+2*o) % 16
                            other = (e+o) % 16
                            actual = (table[e, o] ^ table[e, other] ^
                                      table[end, o] ^ table[end, other])
                            assert actual == potential(p, k, a, e) ^ potential(p, k, a+2*b, end)
                            counts += 1
        print("p, nonzero edge bits by k", p, totals)
    print("Diamonds", counts)


def direct_orientation(p, k, gram, basis):
    """Enumerate rows with positive first coefficient after a unimodular basis change."""
    d, y, e = gram
    a, b, c, f = basis
    assert a*f-b*c == 1 and a % 2 and c % 2 == 0
    cross = -f*c*d+(a*f+b*c)*y-a*b*e
    end = c*c*d-2*a*c*y+a*a*e
    determinant = d*e-y*y
    radius = p << (2*k)
    out = 0
    for first in range(1, isqrt((radius*end*end-1)//determinant)+1, 2):
        width = isqrt(radius*end*end-determinant*first*first-1)
        lo = -((width+first*cross)//end)
        hi = (width-first*cross)//end
        for s in range(lo, hi+1):
            if (s*s-radius) % first:
                continue
            rho = ((first*cross+s*end)**2+first*first*determinant-radius*end*end)//(first*end)
            assert rho < 0 and rho % 2
            out ^= bit(rho)
    return out


@cache
def rescale(mask, d):
    return sum(bit(d*(2*i+1)) for i in range(8) if mask >> i & 1)


def orientations():
    counts = 0
    for x, y, z in level_nodes(5):
        d = x+y
        gram = (d, y, y+z)
        q = y*pow(d, -1, 32) % 32
        for p in HEIGHTS:
            for k in (1, 2, 3):
                identity = direct_orientation(p, k, gram, (1, 0, 0, 1))
                for basis in ((1, 0, 2, 1), (3, -1, 4, -1), (3, 1, 8, 3)):
                    a, _, c, _ = basis
                    expected = potential(p, k, 1, -q) ^ potential(p, k, a, c-q*a)
                    actual = direct_orientation(p, k, gram, basis) ^ identity
                    assert actual == rescale(expected, d)
                    counts += 1
    print("Signed Gram reorientations", counts)


def solutions(p, h):
    """Enumerate i and every positive odd divisor v, with both inequalities allowed."""
    total = p << (2*h)
    for i in range(1, isqrt(total-1)+1):
        rem = total-i*i
        odd = rem//(rem & -rem)
        for small in range(1, isqrt(odd)+1, 2):
            if odd % small == 0:
                yield i, small, rem//small
                if small*small != odd:
                    yield i, odd//small, rem//(odd//small)


def exceptions(p):
    """Slopes 0 and P/2 when k=1."""
    masks = [0, 0]
    for w in range(1, isqrt(16*p-1)+1):
        rem = 16*p-w*w
        for v in range(1, rem+1, 2):
            if rem % v == 0:
                masks[w % 2] ^= bit(v)
    return masks


def slope_mask(p, k, slope, modulus):
    scale = slope & -slope
    raw = potential(p, k, slope//scale, modulus//scale)
    return rescale(raw, 1+slope*slope)


def check_divisors():
    checks = total = 0
    for h in (7, 8, 9):
        strict = 0
        combined = [0]*((1 << (h-2))+1)
        for p in HEIGHTS:
            moduli = [1 << (h+1-k) for k in (1, 2, 3)]
            results = [[0]*(m//4+1) for m in moduli]
            for i, v, m in solutions(p, h):
                total += 1
                strict += v > 4*m and (v-4*m) % 32 in (1, 31)
                index = 2*i*pow(v, -1, moduli[0])
                for modulus, masks in zip(moduli, results, strict=True):
                    slope = least(index, modulus)
                    masks[slope//2] ^= bit(v-4*m)
            for k, (modulus, masks) in enumerate(zip(moduli, results, strict=True), 1):
                for slope in range(2, modulus//2, 2):
                    assert masks[slope//2] == slope_mask(p, k, slope, modulus)
                    checks += 1
            assert [results[0][0], results[0][-1]] == exceptions(p)
            for j, value in enumerate(results[0]):
                combined[j] ^= value
        assert (combined[0], combined[-1]) == (0x15, 0x4d)
        for j, value in enumerate(combined[1:-1], 1):
            odd = j//(j & -j)
            assert (value & 1) == (odd % 8 in (3, 5))
        check_cuts(h, 1 ^ (strict % 2))
    print("Direct positive triples and slope masks", total, checks)
    print("Exceptional masks by p", [bytes(exceptions(p)).hex(' ') for p in HEIGHTS])


def correction(node, k):
    x, y, _ = node
    if k == 2:
        return y % 8 == 4
    d = x+y
    q = y*pow(d, -1, 16) % 16
    return (q in (6, 10)) ^ (d % 16 in (9, 13) and q % 8 != 4)


def check_cuts(h, expected):
    for k in (1, 2):
        value = 0
        for node in level_nodes(h+1-k)[1:]:
            value ^= halfspace(node, k) ^ correction(node, k)
        assert value == expected


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    diamonds()
    orientations()
    check_divisors()
    for h in range(10, 14):
        previous = sum(halfspace(node, 3) for node in level_nodes(h-2)[1:])
        check_cuts(h, 1 ^ (previous % 2))
    print("Mixed rows by k", [len(rows(k)) for k in (1, 2, 3)])
    print("CPU seconds", round(process_time()-start, 4))
