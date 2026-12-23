"""Strict counts at short Gaussian vectors, including all power-of-two slopes."""

from collections import Counter
from functools import cache
from math import gcd, isqrt, pi, sqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bridge import L
from proth_diffusion_fareydual import HEIGHTS, bit, least, rescale, reversal, solutions
from proth_diffusion_walk import divisors


@cache
def edges(p):
    """The change in normalized orientation on one odd-denominator Farey edge."""
    table = reversal(p, 0)
    values = {}
    for c in range(16):
        for f in range(16):
            if (c-f) % 2:
                change = 0
                for e in (2*c, 2*f):
                    for o in (f-c, f+c):
                        change ^= table[e % 16, o % 16]
                values[c, f] = change
    return values


def nonsquare(p, a, e):
    assert p in (3, 5, 7)
    if e % 8 == 4:
        return {3: 0xdb, 5: 0xbd, 7: 0xa5}[p]
    if e % 16 in (6, 10) or (e % 8 == 0 and a % 8 in (3, 5)):
        return 0xff if p == 7 else 0x66
    return 0


def move(table, start, fixed, count):
    """Advance a column by count copies of its Farey neighbor, keeping residues only."""
    a, c, mask = start
    b, f, value = fixed
    end = (c+count*f) % 16
    odd = (a+count*b) % 2
    if not odd:
        return 0, end, None
    if b:
        return 1, end, value ^ table[f, end]
    for _ in range(count % 32):
        after = (c+f) % 16
        mask ^= table[c, after]
        c = after
    assert c == end
    return 1, end, mask


def orientation(p, a, e):
    """Mask difference to (1,0) for a positive odd, e nonnegative even, coprime."""
    assert a % 2 and e % 2 == 0 and a > 0 and e >= 0 and gcd(a, e) == 1
    # An even shear of the second coordinate by 16a leaves each edge and origin fixed in parity.
    c = (e % (16*a))//2
    left = (1, 0, 0)
    right = (0, 1, None)
    while a and c:
        if a <= c:
            count, c = divmod(c, a)
            left = move(edges(p), left, right, count)
        else:
            count, a = divmod(a, c)
            right = move(edges(p), right, left, count)
    return left[2] if a else right[2]


def check_edges():
    checked = 0
    for p in HEIGHTS:
        table = edges(p)
        assert all(v == table[f, c] for (c, f), v in table.items())
        walk = 0
        for c in range(8):
            walk ^= table[c, c+1]
        assert not walk
        assert all(v == table[(c+8) % 16, (f+8) % 16] for (c, f), v in table.items())
        if p == 1:
            continue
        for a in range(1, 16, 2):
            for c in range(16):
                for b in range(1, 16, 2):
                    for sign in (-1, 1):
                        f = (b*c+sign)*pow(a, -1, 16) % 16
                        assert table[c, f] == nonsquare(p, a, 2*c) ^ nonsquare(p, b, 2*f)
                        checked += 1
    assert orientation(1, 5, 32) == 0x3c and orientation(1, 5, 64) == 0xc3
    print("Nonsquare edge checks", checked)


def short_mask(p, h, u, v):
    """All eight offsets of the original strict count in a single short slope."""
    D = u*u+v*v
    assert gcd(u, v) == 1 and u % 2 and v % 2 == 0 and 7*D*D < 1 << (2*h+2)
    j = (v & -v).bit_length()-1
    w = v >> j
    assert h+1-j >= 4
    raw = bit(1)
    if p == 1:
        cross = v*pow(u, -1, D) % D
        end = pow(2, h+2, 32*D)*cross % (32*D)
        for A in range(1, 32, 2):
            if A*D < end:
                raw ^= bit(A)
        d = pow(u, -1, w)
        e = pow(2, h+1-j, 16*w)*d % (16*w)
        raw ^= orientation(1, w, e)
    else:
        raw ^= bit(p) ^ nonsquare(p, w, 0)
    return rescale(raw, D)


def selected(u, v, radius):
    """Pair level j with the adjacent valuation within each odd direction."""
    j = (v & -v).bit_length()-1
    w = v >> j
    upper = j+(j % 2)
    if upper == 2 and u % 8 not in (1, 7):
        return False
    return u*u+(w*w << (2*upper)) <= radius


def power_hits(h):
    """All power slopes with odd four-height strict count for odd h>=7."""
    n = h//2
    assert h % 2 and n >= 3
    hits = set()
    for j in (1, 2):
        D = 1+(1 << (2*j))
        stop = pow(2, h+2+j, 32*D)
        if sum(A*D < stop and A*D % 32 in (1, 31) for A in range(1, 32, 2)) % 2:
            hits.add(j)
    counts = []
    for number in range(h-2, h+2):
        factors = [(int(p), int(e)) for p, e in fmpz(number).factor() if p != 2]
        group = {number//d for d in divisors(factors) if 3 <= number//d <= n}
        assert not hits.intersection(group)
        hits.update(group)
        counts.append(len(group))
    return hits, counts


def quotient_blocks(h):
    """Scan ranges of constant floor((h+2+j)/(2j)) without factoring any input."""
    start = 3
    hits = set()
    blocks = 0
    while start <= h//2:
        quotient = (h+2+start)//(2*start)
        divisor = 2*quotient-1
        stop = min(h//2, (h+2)//divisor)
        first = max(start, (h-2+divisor-1)//divisor)
        last = min(stop, (h+1)//divisor)
        hits.update(range(first, last+1))
        blocks += 1
        start = stop+1
    return hits, blocks


def controls(h):
    P = 1 << (h+1)
    strict = Counter()
    both = Counter()
    for p in HEIGHTS:
        for i, v, m in solutions(p, h):
            a = least(2*i*pow(v, -1, P), P)
            both[a, p] ^= bit(v-4*m)
            if v > 4*m:
                strict[a, p] ^= bit(v-4*m)

    for a in range(2, P//2, 2):
        g = a & -a
        for p in HEIGHTS:
            expected = orientation(p, a//g, P//g)
            assert rescale(expected, 1+a*a) == both[a, p]

    radius = isqrt(P*P//7)
    seen = set()
    paired = 0
    active = 0
    for u in range(1, isqrt(radius)+1, 2):
        for v in range(2, isqrt(radius-u*u)+1, 2):
            if gcd(u, v) > 1:
                continue
            a = least(v*pow(u, -1, P), P)
            assert a not in seen and 0 < a < P//2
            seen.add(a)
            for p in HEIGHTS:
                assert strict[a, p] == short_mask(p, h, u, v)
            if selected(u, v, radius):
                paired += 1
                active += sum(strict[a, p] for p in (3, 5, 7)) % 2
    assert active % 2 == paired % 2 == 0
    if h % 2:
        actual = {j for j in range(1, h+1) if sum(strict[1 << j, p] for p in HEIGHTS) % 2}
        assert actual == power_hits(h)[0]
    print("h, unrestricted masks, strict masks, paired slopes, active", h, P-4, 4*len(seen), paired, active)


def target():
    h = (L+1)//2
    assert h == 83_048_201
    hits, counts = power_hits(h)
    assert counts == [30, 11, 6, 22] and len(hits) == 69
    other, blocks = quotient_blocks(h)
    assert hits == other
    print("Target power slopes, group counts, total, quotient blocks", h, counts, len(hits), blocks)
    print("Smallest and largest marked exponents", sorted(hits)[:6], sorted(hits)[-6:])
    print("Asymptotic fractions", 2/(pi*sqrt(7)), 5/(6*pi*sqrt(7)))
    # Keep even valuations through 12 for the lower bound at the actual height.
    weight = 1/4+sum(2/2**j for j in range(4, 13, 2))
    assert 2*weight/(3.14160*2.64576) > 0.1001
    print("Lower main-term fraction, through valuation 12", 2*weight/(3.14160*2.64576))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_edges()
    for h in range(7, 12):
        controls(h)
    target()
    print("CPU seconds", round(process_time()-start, 4))
