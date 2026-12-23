"""Check a small norm in each large subgroup and the fixed quartic tail."""

from collections import Counter
from math import isqrt

from gfn_theta_weights import rank


def near_center(g, size, root, counts):
    assert root*root % (8*g) == 17
    root %= 4*g
    # Start on either side of 2g and move toward it.
    # Euclid on 4g and twice the root gives an even multiplier.
    previous, t = 4*g, 2*root % (4*g)
    old_a, a = 0, 2
    while 4*size*t > g:
        quotient, remainder = divmod(previous, t)
        previous, t = t, remainder
        old_a, a = a, old_a-quotient*a
    assert 2 <= abs(a) <= 32*size and (a*root-t) % (4*g) == 0
    assert 8*g <= t*t and 4*size*abs(t) <= g
    if (2*g-root)*t < 0:
        a = -a
    i = abs(2*g-root)//abs(t)
    if (1+a*i) % 17 == 0:
        i += 1
        counts["adjusted multipliers"] += 1
    ell = 1+a*i
    assert ell % 2 and ell % 17
    n = 17*ell*ell
    m = root*ell % (4*g)
    assert 20*n*size < 3*g*g
    assert 2*size*abs(m-2*g) <= g and (m*m-n) % (8*g) == 0
    m = min(m, 4*g-m)
    assert n < m*m-(2*g-3*g//size)**2
    if size <= 4096:
        step = 4*g//size
        for j in range(1, size):
            other = (1+j*step)*m % (4*g)
            other = min(other, 4*g-other)
            assert m*m-n > other*other
            counts["competing roots"] += 1
    counts["pole witnesses"] += 1
    return abs(ell)


def colors(ell):
    n = 17*ell*ell
    word = 0
    for a in range(2, isqrt(n)+1, 2):
        if isqrt(n-a*a)**2 == n-a*a:
            word ^= 1 << (((a & -a).bit_length()-1) % 2)
    return word


def witnesses(counts):
    root = 1
    for b in range(1, 97):
        g = 1 << b
        if (root*root-17) % (8*g):
            root += 2*g
        assert not (root*root-17) % (8*g)
        if b < 19:
            continue
        size = 1 << ((b-16)//3)
        for choice in (root, -root):
            ell = near_center(g, size, choice, counts)
            if b <= 22:
                assert colors(ell) in (1, 2)
                assert colors(17*ell) in (0, 3)
                counts["direct norm pairs"] += 1
                print("b, root sign, ell, word", b, choice > 0, ell, colors(ell))


def mul(x, y):
    # Polynomial basis modulo t^4+t+1.
    value = 0
    while y:
        if y & 1:
            value ^= x
        y >>= 1
        x <<= 1
        if x >= 16:
            x ^= 19
    return value


def fourth(x):
    y = mul(x, x)
    return mul(y, y)


def quadratic_classes(counts):
    subfield = {a for a in range(1, 16) if fourth(a) == a}
    points = {a for a in range(2, 16) if mul(a, fourth(a)) == 1}
    assert len(points) == 4 and len(subfield) == 3
    for eta in points | {1}:
        c = mul(eta, eta)
        assert fourth(c) == mul(c, eta)
        classes = {mul(c, b) for b in subfield}
        assert (1 in classes) == (eta == 1)
        counts["quadratic classes"] += len(classes)


def tail_checks(counts):
    limit = 32_769
    odd = [x*x for x in range(1, isqrt(limit)+1, 2)]
    full = bytearray(limit+1)
    for x in odd:
        for a in range(2, isqrt(limit-x)+1, 2):
            depth = (a & -a).bit_length()-1
            full[x+a*a] ^= 1 << (depth % 2)
    for b in range(2, 11):
        modulus = 8 << b
        start = (b+4)//2
        low = bytearray(limit+1)
        tail = bytearray(limit+1)
        for k in range(2, start):
            for y in range(1, (isqrt(limit) >> k)+1, 2):
                offset = (y*y) << (2*k)
                for x in odd:
                    if x+offset > limit:
                        break
                    low[x+offset] ^= 1 << (k % 2)
        for y in range(1, (isqrt(limit) >> start)+1):
            offset = (y*y) << (2*start)
            assert offset % modulus == 0
            weight = 1 << ((start+(y & -y).bit_length()-1) % 2)
            for x in odd:
                if x+offset > limit:
                    break
                tail[x+offset] ^= weight
        for n in range(1, limit+1, 8):
            assert full[n] == low[n] ^ tail[n]
            counts["tail comparisons"] += 1
            counts["wrong colors"] += tail[n] in (1, 2)
    assert counts["wrong colors"]


def circulants(counts):
    for g in (2, 4, 8, 16):
        mask = (1 << g)-1
        boundary = set()
        for word in range(1 << g):
            repeated = word | (word << g)
            orbit = [(repeated >> i) & mask for i in range(g)]
            dimension = rank(orbit)
            step = g//2
            while step:
                trace = 0
                for i in range(0, g, step):
                    trace ^= orbit[i]
                assert bool(trace) == (dimension > g-step)
                if dimension == g-step:
                    boundary.add(step)
                counts["trace tests"] += 1
                step //= 2
        assert len(boundary) == g.bit_length()-1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    totals = Counter()
    h = 48 << 21
    b = 2*h-2
    print("log2 g, log2 subgroup, log2 codimension bound", b, (b-16)//3, b-(b-16)//3)
    witnesses(totals)
    quadratic_classes(totals)
    tail_checks(totals)
    circulants(totals)
    print(dict(totals))
