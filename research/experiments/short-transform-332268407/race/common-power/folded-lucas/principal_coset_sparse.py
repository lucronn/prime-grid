"""Check sparse universal tests for the two-base Mersenne quotient."""
from collections import Counter
from fractions import Fraction
from math import gcd, lcm
from random import Random

from flint import fmpz

from principal_coset_grid import clean_exponent, records


def arc(r, terms, rank):
    """Integer floor of 2r/(terms * r^rank)^(1/(terms-1))."""
    if terms == 1:
        return 0
    n = terms - 1
    limit = (2 * r)**n // (terms * r**rank)
    low, high = 0, 2 * r + 1
    while high - low > 1:
        mid = (low + high) // 2
        if mid**n <= limit:
            low = mid
        else:
            high = mid
    return low


def bound(r, terms, rank):
    if rank == 1:
        return arc(r, terms, 1)
    return max(arc(r, terms, 2), 2 * arc(r, terms // 2, 1))


def width(positions, r):
    ordered = sorted(set(positions))
    gaps = [y - x for x, y in zip(ordered, ordered[1:] + [ordered[0] + r])]
    return r - max(gaps)


def contains_direction(support, r, limit):
    """Exhaustive direction search on a small prime-order torus."""
    for a in range(r):
        for b in range(1 if not a else 0, r):
            projected = [(a*x + b*y) % r for x, y in support]
            if width(projected, r) <= limit:
                return projected
    raise AssertionError("missing short direction")


def controls():
    rng = Random(40827)
    counts = Counter()
    for r in (11, 23, 83):
        q = 2*r + 1
        assert fmpz(q).is_prime() and fmpz(r).is_prime()
        roots = [pow(4, i, q) for i in range(r)]
        assert len(set(roots)) == r and pow(4, r, q) == 1
        for t in range(2, 10):
            for _ in range(8):
                coefficients = [rng.randrange(1, q) for _ in range(t)]
                positions = rng.sample(range(r), t)
                values = [sum(c * roots[x*i % r] for c, x in zip(coefficients, positions)) % q
                          for i in range(r)]
                best = min(width([i*x % r for x in positions], r) for i in range(1, r))
                assert values.count(0) <= best <= arc(r, t, 1)
                counts["one variable"] += 1
                counts["values"] += r
                if t == 2:
                    continue
                support = {(0, 0), (0, 1), (1, 0)}
                while len(support) < t:
                    support.add((rng.randrange(r), rng.randrange(r)))
                support = sorted(support)
                projected = contains_direction(support, r, arc(r, t, 2))
                assert len(set(projected)) >= 2
                if min(Counter(projected).values()) >= 2:
                    counts["no singleton"] += 1
                zeros = 0
                for i in range(r):
                    terms = [(c * roots[i*x % r], y) for c, (x, y)
                             in zip(coefficients, support)]
                    for j in range(r):
                        zeros += sum(c * roots[j*y % r] for c, y in terms) % q == 0
                assert zeros <= r * bound(r, t, 2)
                counts["two variables"] += 1
                counts["values"] += r*r
                # Over C a relation on a direction requires all r grouped sums equal.
                directions = [(1, i) for i in range(r)] + [(0, 1)]
                vanished = 0
                for a, b in directions:
                    sums = [0] * r
                    for index, (x, y) in enumerate(support):
                        sums[(a*x + b*y) % r] += (-1)**index
                    if len(set(sums)) == 1:
                        vanished += 1
                assert vanished <= t - 1
                counts["complex directions"] += len(directions)
    print(dict(counts))


def archival_case():
    p, q = 333_009_373, 1_250_556_775_978_070_123_147_639
    assert q in records()[p] and fmpz(q).is_prime()
    assert pow(2, p, q) == 1
    s = clean_exponent(p, lcm(*range(1, 2049)))
    b = (q - 1) // (2*p)
    r = b // gcd(b, s)
    assert r == 1_877_660_026_070_903 and fmpz(r).is_prime()
    assert gcd(q-1, 2*p*s) == (q-1)//r
    for base in (3, 5):
        assert pow(pow(base, 2*p*s, q), r, q) == 1
    print("Archived p,q,r", p, q, r)
    for t, rank in ((5, 1), (8, 2), (9, 2)):
        per_test = bound(r, t, rank)
        assert per_test == max(bound(r, n, rank) for n in range(rank+1, t+1))
        rate = Fraction(3019 * per_test, r)
        print("Terms, rank, width, 3019-test fraction, necessary test count",
              t, rank, per_test, float(rate), (r + per_test-1)//per_test)
    assert Fraction(3019 * bound(r, 9, 2), r) < Fraction(697, 1000)


def size_bounds():
    # Binomial(2n,n) lower bound minus small primes and higher powers.
    n = 2**51
    interval_bits = 2*n - 53 - 2*(2*n//3) - 52*2**26
    # Charge one nonzero coordinate for each pair and a maximal minor.
    exception_bits = 3019 * (36*3100 + 2*3100 + 1)
    assert interval_bits > exception_bits
    print("Upper bound on log2 mass of exceptional primes", exception_bits)
    print("Lower bound on log2 prime mass for (2^51,2^52]", interval_bits)
    for rank, top in ((1, 5), (2, 9)):
        per_test = max(bound(n, t, rank) for t in range(1 + rank, top + 1)) + 2
        assert 3019 * per_test < n
        print("Worst universal fraction, rank", rank, float(Fraction(3019 * per_test, n)))
    # All-prime version over characteristic zero.
    required_bits = 2*n - 53 - 52*2**26 - 52
    excess = (required_bits + 3152 - 1) // 3152
    assert excess > 1_400_000_000_000
    print("Minimum excess terms, characteristic zero", excess)


if __name__ == "__main__":
    controls()
    archival_case()
    size_bounds()
