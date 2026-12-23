"""Split the signed Gaussian products and test small-height recurrence lifts."""
from hashlib import sha256
from math import prod
from struct import pack
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_gaussian_shared import coordinates, norm

R = 23
S = 117_691_511
K = 15 << 71
LOW = 12
FIRST = 1 << 25
SPAN = 3 << 17
C = norm(R)
ANCHOR = 33_554_593


def split_table(p, roots, start, stop):
    """For each row, produce all signed products in binary order."""
    table = np.ones((len(p), 1 << (stop-start)), dtype=np.int64)
    offset = roots*np.array([(K << start) % int(q) for q in p]) % p
    for bit in range(stop-start):
        d = 1 << bit
        previous = table[:, :d]
        table[:, d:2*d] = previous*((1+offset) % p)[:, None] % p[:, None]
        previous *= ((1-offset) % p)[:, None]
        previous %= p[:, None]
        offset = 2*offset % p
    return table


def join(rows):
    """Sort one copy of the low products and two sets of high targets."""
    p, roots, lhs, rhs = np.asarray(rows, dtype=np.int64).T
    low = split_table(p, roots, 0, LOW)
    high = split_table(p, roots, LOW, R)
    width = 1 << LOW
    half = width//2
    tags = np.arange(2*width, dtype=np.int64)
    packed = np.concatenate((low, high*lhs[:, None] % p[:, None],
                             high*rhs[:, None] % p[:, None]), axis=1)
    packed *= 2*width
    packed += tags
    packed.sort(axis=1)
    entries = packed//(2*width)
    sides = packed % (2*width)
    crossing = ((entries[:, 1:] == entries[:, :-1]) &
                (sides[:, 1:] >= width) & (sides[:, :-1] < width))
    for row, col in zip(*np.nonzero(crossing)):
        key = entries[row, col]
        first = np.searchsorted(entries[row], key)
        last = np.searchsorted(entries[row], key, side="right")
        for lo in sides[row, first:col+1]:
            for flag in sides[row, col+1:last]:
                sign, hi = divmod(int(flag)-width, half)
                index = int(lo)+((half-1-hi) << LOW)
                if sign:
                    index ^= (1 << R)-1
                i = int(roots[row])
                q = int(p[row])
                yield q, q-i if sign else i, index


def screen(w):
    primes = [p for p in range(FIRST+1, FIRST+SPAN, 2) if fmpz(p).is_prime()]
    groups = [primes[j:j+128] for j in range(0, len(primes), 128)]
    products = [prod(map(fmpz, group)) for group in groups]
    rem = w % prod(products)
    residues = {}
    for group, modulus in zip(groups, products):
        small = rem % modulus
        for p in group:
            residues[p] = int(small % p)*pow(2, S, p) % p
    hi_norm = prod(1+(K << j)**2 for j in range(LOW, R))
    rows = []
    for p in primes:
        l = residues[p]
        if p % 4 == 3:
            assert (l*l*C-1) % p
            continue
        assert C % p
        i = int(fmpz(-1).sqrtmod(p))
        common = -pow(l*hi_norm, -1, p)
        rows.append((p, i, common*pow(30+i, -1, p) % p, common*pow(30-i, -1, p) % p))
    hits = []
    for j in range(0, len(rows), 128):
        hits.extend(join(rows[j:j+128]))
    hits.sort()
    for q, i, index in hits:
        x, y = coordinates(R, index)
        l = residues[q]
        assert (1+l*(x+y*i)) % q == (1+2*l*x+l*l*C) % q == 0
    digest = sha256(b"".join(pack("<III", *h) for h in hits)).hexdigest()
    count = len({t for _, _, t in hits})
    assert (len(primes), len(rows), len(hits), count) == (22_698, 11_372, 5677, 5672)
    assert digest == "f877c8466e886c86f5f8d9e5533f7980bc914974a41ff4551e8fb2a7d1602130"
    print("All primes, split primes, strikes, distinct labels, divisors, SHA-256",
          len(primes), len(rows), len(hits), count, len({q for q, _, _ in hits}), digest)
    print("Remaining labels", (1 << R)-count)
    return hits


def direct(p, w):
    """Exhaust all orientations, using real and imaginary coordinates modulo p."""
    def build(start, stop):
        x, y = [1], [0]
        for j in range(start, stop):
            d = (K << j) % p
            x, y = ([(a-d*s*b) % p for s in (-1, 1) for a, b in zip(x, y)],
                    [(b+d*s*a) % p for s in (-1, 1) for a, b in zip(x, y)])
        return np.asarray(x), np.asarray(y)

    a, b = build(0, LOW)
    x, y = build(LOW, R)
    x, y = (30*x-y) % p, (x+30*y) % p
    l = int(w % p)*pow(2, S, p) % p
    desired = -(1+l*l*C)*pow(2*l, -1, p) % p
    hits = []
    for j in range(0, len(x), 128):
        real = (x[j:j+128, None]*a-y[j:j+128, None]*b) % p
        hits.extend((np.flatnonzero(real == desired)+(j << LOW)).tolist())
    return hits


def run_screen(w):
    begin = process_time()
    hits = screen(w)
    elapsed = process_time()-begin
    begin = process_time()
    for p in (33_554_509, ANCHOR):
        found = direct(p, w)
        assert found == sorted(t for q, i, t in hits if q == p)
        print("Direct check", p, found)
    print("Screen CPU s, two direct scans CPU s", elapsed, process_time()-begin)
    return hits


def anchor(w):
    """Find a full-size occurrence of a nonconstant orbit by affine point arithmetic."""
    p = ANCHOR
    i = 19_115_650
    a, b = coordinates(R, 2_951_799)
    assert (i*i+1) % p == 0
    assert (1+pow(2, S, p)*int(w % p)*(a+i*b)) % p == 0

    def add(left, right):
        if left is None:
            return right
        if right is None:
            return left
        x, y = left
        u, v = right
        if x == u:
            if (y+v) % p == 0:
                return None
            slope = (3*x*x-225)*pow(2*y, -1, p) % p
        else:
            slope = (y-v)*pow(x-u, -1, p) % p
        out = (slope*slope-x-u) % p
        return out, (slope*(x-out)-y) % p

    def multiple(n):
        current = None
        for bit in bin(n)[2:]:
            current = add(current, current)
            if bit == "1":
                current = add(current, (60, 450))
        return current

    period = 33_565_428
    assert multiple(period) is None
    point = multiple(int(w % period)*C % period)
    x = point[0]*pow(15, -1, p) % p
    assert x == 22_063_707
    orbit = []
    t = (x*x-1)*pow(x*x+1, -1, p) % p
    values = {(a+i*b) % p for a in range(-32, 33) for b in range(-32, 33)
              if a*a+b*b <= 32*32}
    for _ in range(4):
        orbit.append(t)
        assert values & {z*t % p for z in values} == {0}
        t = pow(2*t*t-1, -1, p)
    assert t == orbit[2]
    print("Anchor modulus, normalized x, orbit", p, x, orbit)


def height_bounds():
    h = 2*3**(R-1)*sum(75+j for j in range(R))
    loss = 3*h//2+5*3**R+1981*2**R
    budget = (1 << R)*332_192_813-loss
    for variants in (1, 2):
        limit = (budget-1-4*variants)//(6*variants)
        assert 1+(4 << (48-variants)) > limit
        degree = (limit-332_192_815)//166_098_388+1
        print("Conjugate choices, lift bit threshold, Laurent width", variants, limit, degree)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    w = fmpz.primorial_ui(FIRST)//30
    anchor(w)
    height_bounds()
    run_screen(w)
