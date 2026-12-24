"""Check cross-step plane reuse bounds and replay the scaled parity carry."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, prod
from random import Random

from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_bridge import Bridge
from gfn_discovery_parity_check import GUARD, N, output_limit, recover, shift, square, value
from gfn_discovery_parity_kernel import plan as first


LOW, HIGH = 810_000_000, 1_104_000_000
MIN_S, MIN_D = 1 << 149, 458
ERROR = F(4, 65536)
DRAWS = (16388, 24580, 32772, 40964, 49148)


def extent(k, q):
    return {1: q-1, 2: q-1, 3: 1 << 49, 4: 1 << 19}[k]


def bounds():
    """Upper bounds use the largest field product and the smallest admissible S."""
    assert N == 1 << 21 and 24 < GUARD*5450*MIN_D**2
    assert LOW**6 > 2*(1 << 159)
    assert all(d % 8 == 4 and 16384 < d < 49152 for d in DRAWS)
    assert min(b-a for a, b in zip(DRAWS, DRAWS[1:])) > 65536//32
    inv_s = F(1, MIN_S)

    def perturb(norm):
        assert norm < 24
        return 3*(norm+65*inv_s)/MIN_D+ERROR

    for k in range(1, 5):
        q, small = HIGH**k, LOW**k
        e = extent(k, q)
        assert k <= 2 or 2*e < small
        radius = F(1, 4*small)+(1+2*q*e)*inv_s
        deviation = 2*q*e*inv_s
        if k == 1:
            radius += 4*q*inv_s
            deviation = F(1, 4*small)+(1+4*q*q*(4*q+1)+4*N*q**4)*inv_s
        cost = 3*deviation+perturb(N*radius**2)
        assert radius < F(MIN_D, 4) and cost < F(1, 4)
        print("Cached fields, dense floor error cap", k, float(cost))

    # All five spike tests, including a spike at the constant term.
    ratio = HIGH**5*inv_s
    assert F(8*LOW**5, HIGH**5) > F(4, 3) and 24*ratio < 56
    assert 2-4*HIGH**4*inv_s > F(4, 3) and 6+12*HIGH**4*inv_s < 56
    radius = max(inv_s+2*ratio, F(1, 4*LOW)+(1+2*HIGH**4)*inv_s)
    assert radius < F(MIN_D, 4) and perturb(radius**2) < F(1, 6)
    assert 3*(10+65)*inv_s/MIN_D+ERROR < F(1, 64)
    print("Spike floor error cap", float(perturb(radius**2)))


def anchor(s, q, k):
    return 1 if k == 5 else (s+2*q)//(4*q)


def safe_draw(s, q, a, base):
    offsets = (base**2, 4*q*q, -4*q*q, base**2-4*q*q)
    for draw in DRAWS:
        residues = [(draw*s+65536*a*x) % (65536*s) for x in offsets]
        if all(1024*s < r < 64512*s for r in residues):
            return draw
    raise AssertionError("no admissible offset")


def replay(p, bridge, limits, rng, counts, x, draw, a):
    """Compare the actual parity carry against the H identity and integer powers."""
    n, radix = len(x), p.radix
    assert 4*max(map(abs, x)) < radix
    image = [[t*scale % q for t in x] for q, _, _, scale in p.fields]
    for i in range(n):
        terms, high = bridge.lift([plane[i] for plane in image])
        assert bridge.outgoing(terms, high, draw, counts) == 0
    c = square(x)
    assert max(map(abs, c)) < 24*p.s**2 < GUARD*p.s*p.t
    inverse = recover(c, image, p.fields, limits, rng, counts)
    rows = [p.transport(v, t & 1, counts) for v, t in zip(inverse, c, strict=True)]
    projection = p.project(rows, c, [draw]*n, a, counts)
    z, parity, _ = p.emit(projection, a, counts)
    b = [(word-entry[0])//p.s for word, entry in zip(c, rows, strict=True)]
    h = [data[3]+a*t for data, t in zip(projection, b, strict=True)]
    predicted = [a*p.d*t-radix*u+v for t, u, v in zip(c, h, shift(h), strict=True)]
    assert predicted == z and parity == [t & 1 for t in z]
    assert (value(z, radix)-a*p.d*value(x, radix)**2) % (radix**n+1) == 0
    counts["squares"] += 1
    return h, z


def dense(p, q, k, n, a, run, rng, counts):
    base = anchor(p.s, q, k)
    if k == 1:
        m = p.s//(16*q*q)
        root = isqrt(m*p.s)
        base = root+int(m*p.s > root*(root+1))
    cap = extent(k, q)
    for sample in range(4):
        e = [2*rng.randint(-cap//2, cap//2) for _ in range(n)]
        if sample < 2:
            e = [cap if sample else -cap]*n
        if k > 1:
            e[::2] = [0]*(n//2)
        x = [2*q*t for t in e]
        x[0] += base
        h, z = run(x, 32764, a)
        assert all((v-(base if i == 0 else 0)) % (2*q) == 0 for i, v in enumerate(x))
        if k == 1:
            expected = [a*t for t in e]
            expected[0] += a*m
            assert h == expected
            assert [t & 1 for t in z] == [0, m & 1]+[0]*(n-2)
        else:
            assert h[1::2] == [a*t for t in e[1::2]]
        counts["dense masks"] += 1


def spikes(p, q, k, n, a, run, counts):
    base = anchor(p.s, q, k)
    draw = safe_draw(p.s, q, a, base)
    assert gcd(q, p.radix**n+1) == 1
    for j in range(n):
        minus, plus = [base]+[0]*(n-1), [base]+[0]*(n-1)
        minus[j] -= 2*q
        plus[j] += 2*q
        assert all((x-y) % (2*q) == 0 for x, y in zip(plus, minus, strict=True))
        hm, zm = run(minus, draw, a)
        hp, zp = run(plus, draw, a)
        delta = [x-y for x, y in zip(hp, hm, strict=True)]
        assert 0 < delta[j] < 60 and gcd(delta[j], q) == 1
        assert sum(t != 0 for t in delta) == 1
        change = [(x-y) % q for x, y in zip(zp, zm, strict=True)]
        expected = [(v-p.radix*u) % q for u, v in zip(delta, shift(delta), strict=True)]
        assert change == expected and any(change)
        assert change[(j+1) % n] == (-delta[j] if j == n-1 else delta[j]) % q
        counts["cache collisions with distinct outputs"] += 1


def check(p):
    fields = [q for q, *_ in p.fields]
    assert p.s > MIN_S and MIN_D <= p.d <= 638 and p.s*p.t >= 5450*p.radix**2
    assert all(LOW < q < HIGH and pow(p.radix, N, q) != q-1 for q in fields)
    assert all(prod(group) > 2*p.radix for group in combinations(fields, 6))
    counts, rng = Counter(), Random(20261224063+p.d)
    bridge = Bridge(p)
    limits = {q: output_limit(q) for q in fields}

    def run(x, draw, a):
        return replay(p, bridge, limits, rng, counts, x, draw, a)

    for a in (1, 3):
        for k in range(1, 6):
            for group in combinations(fields, k):
                q = prod(group)
                base = anchor(p.s, q, k)
                safe_draw(p.s, q, a, base)
                assert 4*p.s < 24*a*base*q < 168*p.s
                counts["physical subset and factor checks"] += 1
            # Both ends cover the complete variable bank and a fixed bank.
            for group in (fields[:k], fields[-k:]):
                q = prod(group)
                spikes(p, q, k, 16, a, run, counts)
                if k < 5:
                    dense(p, q, k, 16, a, run, rng, counts)
    print("Plan", p.d, dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable integer assertions")
    bounds()
    check(first())
    check(second())
