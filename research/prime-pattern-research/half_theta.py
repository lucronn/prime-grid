"""Half theta support, order tests, and identical-pool comparison."""

from collections import Counter
from math import gcd, isqrt, prod

from binary_rank import timed
from character import jacobi
from dyadic import prove
from dyadic_check import replay
from overlap_check import factor
from primitive import divide, divisors, phi, rotate
from structure import primes_through


def half(n):
    """Toggle the square residues of one sign representative per pair."""
    bits = bytearray(n)
    for j in range(1, (n+1)//2):
        bits[j*j % n] ^= 1
    return bits


def symmetric(bits):
    return bytearray([0])+bytearray(a ^ b for a, b in zip(bits[1:], bits[:0:-1]))


def pack(bits):
    return sum(b << j for j, b in enumerate(bits))


def twist(n, g):
    value = 0
    for j in range(1, (n+1)//2):
        value ^= 1 << (g*j*j % n)
    return value


def by_axes(n, parts):
    """Compute the binary vector from prime-power root multiplicities."""
    q = (prod(p**(e//2) for p, e in parts)-1)//2 % 2
    a = 0
    for p, e in parts:
        other = n//p**e
        for j in range(e, 0, -2):
            d = p**j
            for u in range(1, d):
                if u % p == 0:
                    continue
                pos = 1 << (u*(n//d))
                if pow(other*u, (p-1)//2, p) == 1:
                    q |= pos
                if p % 4 == 3:
                    a |= pos
    return q, a


def support_size(parts):
    return sum((p**(e+1)-p**((e+1) % 2))//(p+1) for p, e in parts if p % 4 == 3)


def overlap(n, parts, size):
    if any(p % 4 == 1 for p, _ in parts) or len(parts) > 2:
        return 0
    if len(parts) == 2:
        return 2
    return 2*size-n


def algebra():
    checks = Counter()
    primes = primes_through(511)
    for n in range(3, 512, 2):
        parts = factor(n, primes)
        bits = half(n)
        q, a = pack(bits), pack(symmetric(bits))
        assert (q, a) == by_axes(n, parts)
        assert (q >> 1) & 1 == (len(parts) == 1)
        size = support_size(parts)
        assert size == a.bit_count()
        assert (size == n-1) == (n in primes and n % 4 == 3)
        expected = overlap(n, parts, size)
        for shift in range(1, n):
            if gcd(shift, n) == 1:
                assert (a & rotate(a, shift, n)).bit_count() == expected
                checks["unit shifts"] += 1
        checks["rings"] += 1
        checks["coefficients"] += n
        checks["squares"] += isqrt(n)**2 == n
        checks["repeats"] += any(e > 1 for _, e in parts)
        checks["overlap two mixed exponent"] += (
            expected == 2 and len(parts) == 2 and n % 4 == 3)
        transforms = {g: q ^ twist(n, g) for g in (-1, 2, 3, 5, 7) if gcd(n, g) == 1}
        assert transforms[-1] == a
        for d in divisors(n):
            modulus = phi(d)
            gauss_square = (n//d)**2*d*(-1)**((d-1)//2)
            assert divide(transforms[2], modulus)[1] == ((gauss_square-1)//4) % 2
            for g, image in transforms.items():
                assert divide(image, modulus)[1] == (jacobi(g, d) < 0)
                checks["orientations"] += 1
            checks["orders"] += 1
    print("coefficient, overlap and cyclotomic tests", dict(checks))


def direct(n):
    return sum(j*j % n == 1 for j in range(1, (n+1)//2)) % 2


def vector(n):
    return half(n)[1]


def support(n):
    return sum(symmetric(half(n))) == n-1


def compare():
    costs = Counter()
    with timed(costs, "common"):
        candidates = {}
        base = primes_through(64)
        for n in range(7, 12, 2):
            for k in range(1, 65, 3):
                candidates.setdefault((k << n)-1, (n, k))
        pool = [v for v in candidates if all(v % p for p in base)]
    with timed(costs, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
        deep = [v for v in pool if all(v == p or v % p for p in extra)]
    with timed(costs, "labels"):
        primes = primes_through(isqrt(max(pool)))
        parts = {v: factor(v, primes) for v in pool}
        positive = [v for v in pool if parts[v] == [(v, 1)]]
    print("grid, TF64, prime, terms", len(candidates), len(pool), len(positive),
          sum((v-1)//2 for v in pool))
    kept = {"uniform": pool, "TF997": deep}
    for screen in (direct, vector, support):
        with timed(costs, screen.__name__):
            kept[screen.__name__] = [v for v in pool if screen(v)]
        assert kept[screen.__name__] == positive
    for name, selected in kept.items():
        with timed(costs, name):
            hits = [v for v in selected if prove(*candidates[v])]
            assert all(replay(*candidates[v]) for v in hits)
        assert hits == positive
        print(name, "tests, hits, lift, seconds", len(selected), len(hits),
              len(pool)/len(selected), costs[name]+costs["common"])
    print("composite N and support", [(v, support_size(parts[v])) for v in pool if v not in positive])
    print("phase seconds", dict(costs))


if __name__ == "__main__":
    algebra()
    compare()
