"""Independent exact prime-count checks for reduced Proth grids."""

from itertools import product
from math import prod

import numpy as np
from flint import ctx, fmpz, nmod_poly


BITS = 24
MODULUS = 1 << BITS
ROOTS = [1 << j for j in range(1, 7)]
DENOMINATOR = prod(1 - r for r in ROOTS)


def polynomial(roots):
    """Coefficients of the monic product, constant term first."""
    coeff = [1]
    for r in roots:
        coeff = [a - r*b for a, b in zip([0] + coeff, coeff + [0], strict=True)]
    return coeff


def moments(histogram):
    return [sum(n * (1 << (k*j)) for k, n in enumerate(histogram)) for j in range(8)]


def decode(counts, bits):
    coeff = polynomial([0] + ROOTS)
    precision = [bits - ((a & -a).bit_length() - 1) for a in coeff[1:]]
    assert precision == [bits - v for v in (21, 15, 10, 6, 3, 1, 0)]
    modulus = 1 << bits
    total = 0
    for j, required in enumerate(precision, 1):
        total += coeff[j] * (counts[j] % (1 << required))
    return total * pow(DENOMINATOR, -1, modulus) % modulus


def ambiguity():
    difference = polynomial([1] + ROOTS)
    left = [max(a, 0) for a in difference]
    right = [max(-a, 0) for a in difference]
    size = sum(left)
    assert size == sum(right) == 4_922_775
    assert right[0] - left[0] == 1 << 21
    for labels in ((1 << 23) - 214, 1 << 23):
        for hist in (left, right):
            hist[1] += labels - sum(hist)
            assert decode(moments(hist), labels.bit_length()) == hist[0]
        assert moments(left)[:7] == moments(right)[:7]
        print("Equal moments 0 through 6, padded labels, prime counts", labels, left[0], right[0])


def check(labels, s):
    """Compare the two counting identities against independent decisions."""
    modulus = 1 << min(s, BITS)
    histogram = [0] * 8
    aggregate = 0
    primes = 0
    for n, z in labels:
        assert 1 < n < 1 << (2*s) and n % (1 << s) == 1 and n % 12 == 5
        prime = bool(fmpz(n).is_prime())
        assert (pow(3, (n-1)//2, n) == n-1) == prime == (z == 1)
        primes += prime
        assert z > 0 and z.bit_count() == 1
        histogram[z.bit_length()-1] += 1
        term = z * prod(z - r*n for r in ROOTS)
        assert term % modulus == prime * DENOMINATOR % modulus
        aggregate += term
    assert decode(moments(histogram), 23) == decode(moments(histogram), 24) == primes
    assert aggregate * pow(DENOMINATOR, -1, modulus) % modulus == primes
    print("s, root counts, primes", s, [z for _, z in labels], primes)


def small_grid():
    """Count by actual residues before comparing with the factor-count formula."""
    visited = 0
    for s in (10, 12, 14):
        labels = []
        for seed in (13, 25):
            for row in (1, 25):
                n = 1 + ((seed*row) << s)
                end = (n+1)//2
                visited += end-1
                roots = []
                for start in range(1, end, 32768):
                    x = np.arange(start, min(start+32768, end), dtype=np.int64)
                    roots.extend(x[(x*x-1) % n == 0].tolist())
                factors = fmpz(n).factor()
                assert len(roots) == 1 << (len(factors)-1)
                labels.append((n, len(roots)))
                if n < 60_000:
                    support = [0] * end
                    for x in roots:
                        support[x] = 1
                    period = nmod_poly([1] + [0]*(n-1) + [1], 2)
                    rank = n - period.gcd(nmod_poly(support, 2)).degree()
                    phi = prod((int(p)-1) * int(p)**(e-1) for p, e in factors)
                    assert 2*rank >= phi
                    print("Period, binary rank, lower bound", n, rank, phi//2)
        check(labels, s)
    print("Canonical residues visited", visited)


def wheel_controls():
    """Generate factored labels with one through eight distinct prime divisors."""
    s = 111
    scale = int(fmpz.primorial_ui(19)//6) << s
    step = scale * 3 * MODULUS
    small = (23, 29, 31, 37, 41, 43, 47)
    labels = []
    for k, offset in enumerate((8, 4, 8, 0, 14, 13, 3, 33)):
        prefix = prod(small[:k])
        p = (1+scale) * pow(prefix, -1, step) % step + offset*step
        factors = small[:k] + (p,)
        assert all(fmpz(q).is_prime() for q in factors) and len(set(factors)) == k+1
        n = prefix*p
        assert n % step == 1 + scale
        basis = [(n//q) * pow(n//q, -1, q) for q in factors]
        roots = set()
        for signs in product((-1, 1), repeat=len(factors)):
            x = sum(c*b for c, b in zip(signs, basis, strict=True)) % n
            assert x*x % n == 1
            roots.add(min(x, n-x))
        assert len(roots) == 1 << k
        labels.append((n, len(roots)))
    check(labels, s)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    ctx.threads = 1
    ambiguity()
    small_grid()
    wheel_controls()
