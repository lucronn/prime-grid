"""Search small 64-bit gaps and replay mixed-sign quartic twists."""

from collections import Counter
from math import prod
from random import Random

from flint import fmpz, nmod_poly

from prime_norm_window_wheel_narrowfold import exact_root, sqrt_unit
from prime_norm_window_wheel_quarticnegpack import conjugate, good_thomas, mul, power
from prime_norm_window_wheel_quarticwide import LENGTH, VALUES, m, q


WORD = 1 << 64
ROWS = tuple(v for v in VALUES if abs(v) <= 239)
N = m.SHORT
R = N//6


def mixed_catalog(order=N, rows=ROWS):
    """Return the first two split primes for each v in descending order."""
    active = set(rows)
    fields = {v: [] for v in rows}
    count = checks = 0
    for step in range(5000):
        p = (WORD//order-step)*order-1
        if not fmpz(p).is_prime():
            continue
        count += 1
        x = nmod_poly([0, 1], p)
        for v in tuple(active):
            checks += 1
            f = nmod_poly([1, 0, v % p, 1, 1], p)
            if pow(x, p-1, f) != 1:
                continue
            roots = sorted(int(z) for z, _ in f.roots())
            assert len(set(roots)) == 4
            assert all((z**4+z**3+v*z*z+1) % p == 0 for z in roots)
            fields[v].append((p, roots))
            if len(fields[v]) == 2:
                active.remove(v)
        if not active:
            break
    if active:
        raise RuntimeError(f"incomplete order {order}: {sorted(active)}")
    print("order, primes, polynomial checks", order, count, checks)
    return fields


def report(order, fields):
    unit = order & -order
    offsets = {v: [(WORD-1-p)//unit for p, _ in pair] for v, pair in fields.items()}
    largest = max(ks[-1] for ks in offsets.values())
    gap = 1+unit*largest
    print("k, gap, witnesses", largest, gap, [(v, ks) for v, ks in offsets.items()
                                              if ks[-1] == largest])
    print("coverage below 2^32, 2^33",
          [sum(1+unit*ks[-1] < 1 << b for ks in offsets.values()) for b in (32, 33)])
    print("minimum product / 2^128",
          min(prod(p for p, _ in pair) for pair in fields.values())/WORD**2)


def generator(p, n):
    """Choose eta^2 of order n with eta^(n/2) = i, including norm -1."""
    eta = sqrt_unit(exact_root(p, n, (2, 3)), p)
    if power(eta, n//2, p) != (0, 1):
        eta = conjugate(eta, p)
    norm = (-1)**((p+1)//n)
    assert power(eta, n//2, p) == (0, 1)
    assert power(eta, p+1, p) == (norm % p, 0)
    rho = power(eta, 3, p)
    assert power(rho, n//6, p) == (0, 1)
    assert mul(rho, conjugate(rho, p), p) == (norm % p, 0)
    return eta


def endpoints(fields):
    generators = {}
    stats = Counter()
    for v, pair in fields.items():
        for p, roots in pair:
            assert (p+1) % N == 0 and WORD-p < 2**32
            if p not in generators:
                generators[p] = generator(p, N)
            eta = generators[p]
            zeta = mul(eta, eta, p)
            parity = ((p+1)//N) % 2
            inv = pow(N, -1, (p-1)//2)
            for t in (-1, 1):
                for root in roots:
                    x = t*root % p
                    assert (x**4+t*x**3+v*x*x+1) % p == 0
                    negative = pow(x, (p-1)//2, p) == p-1
                    for a in (q.START, q.START+LENGTH-1):
                        y = x*pow(2, -a, p) % p
                        real = pow(-y if negative else y, inv, p)
                        h = (real, 0)
                        if negative:
                            h = mul(h, eta, p)
                            assert mul(conjugate(h, p), zeta, p) == tuple(
                                z*(-1)**parity % p for z in h)
                        assert power(h, N, p) == (y, 0)
                        stats[parity, negative] += 1
    print("distinct primes and twists by k parity, negative", len(generators), dict(stats))
    assert sum(stats.values()) == 5088


def toy_prime(n, parity):
    top = WORD//n
    for j in range(top-(top-parity) % 2, top-1024, -2):
        p = j*n-1
        if fmpz(p).is_prime():
            return p
    raise RuntimeError("toy field exhausted")


def toy_squares():
    """Check the full odd-phase correction against direct wrapped convolution."""
    rng = Random(20261220453)
    stats = Counter()
    for n in (24, 48, 96):
        half = n//2
        for odd in (0, 1):
            p = toy_prime(n, odd)
            eta = generator(p, n)
            for _ in range(4):
                data = [rng.randrange(p) for _ in range(n)]
                y = -pow(rng.randrange(1, p), 2, p) % p
                b = pow(-y, pow(n, -1, (p-1)//2), p)
                assert pow(b, n, p) == -y % p
                weights = [pow(b, j, p) for j in range(n)]
                values = [d*w % p for d, w in zip(data, weights, strict=True)]
                packed = [(values[j], -values[j+half] % p) for j in range(half)]
                result = good_thomas(packed, eta, p)
                digits = [a for a, b0 in result]+[-b0 for a, b0 in result]
                plain = [d*pow(half*w, -1, p) % p
                         for d, w in zip(digits, weights, strict=True)]
                corrected = [v*(-1)**(odd*j) % p for j, v in enumerate(plain)]
                direct = [0]*n
                for i, left in enumerate(data):
                    for j, right in enumerate(data):
                        direct[(i+j) % n] += left*right*(y if i+j >= n else 1)
                assert corrected == [z % p for z in direct]
                assert (plain != corrected) == bool(odd)
                stats["digits"] += n
                stats["squares"] += 1
                stats["failed uncorrected"] += odd
    print("toy checks", dict(stats))


if __name__ == "__main__":
    assert len(ROWS) == 159 and R == 1 << 18
    for order in (3 << 20, 27 << 20, 27 << 19, N):
        catalog = mixed_catalog(order)
        report(order, catalog)
        if order == N:
            endpoints(catalog)
    toy_squares()
