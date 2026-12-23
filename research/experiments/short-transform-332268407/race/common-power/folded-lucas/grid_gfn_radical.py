"""Small exact controls for quadratic primitive-root formulas on the Fermat grid."""

from collections import Counter
from itertools import product
from math import gcd, prod

from flint import ctx, fmpz


def square_roots(value, factors):
    """Control only. Use the known factors to supply every possible square root."""
    pieces = []
    n = prod(q**e for q, e in factors)
    for q, e in factors:
        assert value % q
        if pow(value, (q-1)//2, q) != 1:
            return
        x = int(fmpz(value).sqrtmod(q))
        modulus = q
        for _ in range(1, e):
            correction = ((value-x*x)//modulus) * pow(2*x, -1, q) % q
            x += correction*modulus
            modulus *= q
        assert (x*x-value) % modulus == 0
        other = n//modulus
        pieces.append(x * other * pow(other, -1, modulus) % n)
    for signs in product((-1, 1), repeat=len(pieces)):
        root = sum(s*x for s, x in zip(signs, pieces)) % n
        assert (root*root-value) % n == 0
        yield root


def split_case(a, d, n, factors, aligned, counts):
    """Select a or a^3 with the sign of a supplied square root of two."""
    h = (a**(d//4) - a**(3*d//4)) % n
    assert h*h % n == 2
    answers = set()
    for r in square_roots(2, factors):
        y = ((a+a**3)*2 + (a-a**3)*h*r) * pow(4, -1, n) % n
        assert pow(y, d, n) == n-1
        assert (y in aligned) == (r in (h, n-h))
        assert (y in aligned) == (gcd(r-h, n) in (1, n))
        answers.add(y)
    assert len(answers) == 1 << len(factors)
    assert len(answers & aligned) == 2
    counts["split roots"] += len(answers)
    counts["split misaligned"] += len(answers)-2


def nonsplit_case(a, d, n, factors, aligned, counts):
    """Even given a square root of a, compare both signs to the formal identity."""
    assert 8*d < a
    roots = set(square_roots(a, factors))
    if not roots:
        assert any(q % (4*d) != 1 for q, _ in factors)
        return
    assert len(roots) == 1 << len(factors)
    assert all(q % (4*d) == 1 for q, _ in factors)
    counts["sqrt(a) labels"] += 1
    counts["sqrt(a) choices"] += len(roots)
    powers = [pow(a, j, n) for j in range(2*d)]
    for r in roots:
        for ell in range(d):
            inverse = pow(1+r*powers[ell], -1, n)
            for k in range(1, 2*d, 2):
                for j in range(2*d):
                    y = (powers[k]+powers[j]*r) * inverse % n
                    automatic = (j-k-ell) % (2*d) == 0
                    assert (y in aligned) == automatic
                    counts["ratios"] += 1
                    counts["aligned"] += automatic
                    counts["other roots"] += not automatic and pow(y, d, n) == n-1


def towers():
    """At each height give the ratio one radical and all its global rotations."""
    d = 4
    counts = Counter()
    for a in (73 << 160, 160**32):
        n = a**d+1
        r = a
        if a == 73 << 160:
            assert 73**4 < 1 << 640 and pow(3, (n-1)//2, n) == n-1
            for _ in range(5):
                r = int(fmpz(r).sqrtmod(n))
        else:
            assert n % 257 == 0
            r = 160
        assert pow(r, 32, n) == a
        aligned = {pow(a, k, n) for k in range(1, 2*d, 2)}
        for level in (2, 4, 8, 16, 32):
            assert (4*d*level)**(level//2) < a
            first = pow(r, 32//level, n)
            roots = {pow(first, 1+2*d*i, n) for i in range(level)}
            assert len(roots) == level
            for root in roots:
                assert pow(root, level, n) == a
                inverse = pow(1+root, -1, n)
                for j in range(1, 2*d*level, 2):
                    y = (a+pow(root, j, n))*inverse % n
                    assert (y in aligned) == (j == level+1)
                    counts["ratios"] += 1
                    counts["aligned"] += y in aligned
                    counts["other roots"] += y not in aligned and pow(y, d, n) == n-1
    print("Higher roots", dict(counts))


def replay():
    ctx.threads = 1
    counts = Counter()
    histogram = Counter()
    for d, s in ((4, 7), (8, 5)):
        for b in range(5, 1 << s, 2):
            if b % 3 == 0:
                continue
            a = b << s
            n = a**d+1
            factors = [(int(q), e) for q, e in fmpz(n).factor()]
            assert prod(q**e for q, e in factors) == n
            assert all(fmpz(q).is_prime() and q % (2*d) == 1 for q, _ in factors)
            assert bool(fmpz(n).is_prime()) == (len(factors) == 1)
            histogram[len(factors)] += 1
            counts["repeated factor labels"] += any(e > 1 for _, e in factors)
            aligned = {pow(a, k, n) for k in range(1, 2*d, 2)}
            split_case(a, d, n, factors, aligned, counts)
            nonsplit_case(a, d, n, factors, aligned, counts)
    print("Labels by distinct prime count", dict(sorted(histogram.items())))
    print("Controls", dict(counts))
    towers()
    for level, bits in ((2, 306), (4, 147), (8, 67), (16, 27), (32, 6)):
        dimension = (1 << 19)*level
        maximum = (4*dimension*((1 << bits)-1)**2)**(level//2)
        assert maximum < 1 << 634
        print("Level, coefficient bits, bound bits", level, bits, maximum.bit_length())


if __name__ == "__main__":
    replay()
