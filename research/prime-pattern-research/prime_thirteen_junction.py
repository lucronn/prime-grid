"""The two second lines, their exact endpoints, and the overlap after rescaling."""

from fractions import Fraction
from itertools import combinations
from math import comb, gcd, prod

from flint import fmpz
from gmpy2 import is_prime

from prime_thirteen_radial import ANCHORS, GAP, HITS, TERMS, picture, verify
from structure import primes_through

(U, INDEX), (V, INDEX2) = HITS
PIVOT = ANCHORS[INDEX]
A, B = U*GAP, V*GAP
ORIGINAL = set(range(-7, 6))
FIRST = {j*U for j in range(14)}
SECOND = {j*V for j in TERMS}
ALL = ORIGINAL | FIRST | SECOND
CROSS = {(x, 0) for x in TERMS} | {(INDEX, y) for y in TERMS}
SIDE = {(x, y) for x in TERMS for y in TERMS} - CROSS


def check_lines():
    assert INDEX == INDEX2 == 7 and PIVOT == 15_143_833
    assert len(ALL) == 38 and gcd(U, V) == 1
    for r in ALL:
        n = PIVOT + r*GAP
        assert fmpz(n).is_prime() and is_prime(n)
    stops = [(-8, 29), (6, 589), (14*U, 589), (13*V, 1201)]
    for r, divisor in stops:
        n = PIVOT + r*GAP
        assert 1 < divisor < n and n % divisor == 0
        print("Break", n, "=", divisor, "x", n//divisor)
    assert PIVOT-A < 0 and PIVOT-B < 0
    assert gcd(PIVOT+6*GAP, PIVOT+14*A) == 19*31
    assert (14*U-6) % 589 == 0
    print("Distinct primes", len(ALL), "A14", PIVOT+13*A,
          "common factor", gcd(PIVOT+6*GAP, PIVOT+14*A))


def allowed(offsets, q):
    """Permitted pivot residues. Positions are measured in units of 30,030."""
    return set(range(q)) - {(-r*GAP) % q for r in offsets}


def residue_rules():
    # Thirteen terms alone already select the eighth prime.
    usable = []
    for multiplier in (U, V):
        step = multiplier*GAP
        left = allowed({j*multiplier for j in TERMS}, 17)
        assert left == {i*step % 17 for i in range(1, 5)}
        rows = {i+1 for i, a in enumerate(ANCHORS) if a % 17 in left}
        assert rows == {i+1 for i, a in enumerate(ANCHORS)
                        if all((a+j*step) % 17 for j in TERMS)}
        print("Step mod 17, start residues, original rows", step % 17, sorted(left), sorted(rows))
        usable.append(rows)
    assert usable == [{1, 4, 8, 11}, {7, 8}]
    assert A % 17 == (3*B) % 17 == PIVOT % 17 == 12
    assert {3*i % 17 for i in range(1, 5)} & {1, 2, 3, 4} == {3}
    impossible = set()
    for ratio in range(1, 17):
        starts = {z for z in range(1, 17)
                  if all((z+j*step) % 17 for j in TERMS for step in (1, ratio))}
        assert starts == {i*ratio % 17 for i in range(1, 5)} & {1, 2, 3, 4}
        if not starts:
            impossible.add(ratio)
    assert impossible == {8, 11, 14, 15, 16}
    # A small marked prime would have to be the first original term.
    for first in primes_through(41):
        assert any(not is_prime(first+j*GAP) for j in TERMS)
    for q, residue in ((17, 12), (19, 16)):
        assert allowed(ALL, q) == {residue}
        assert {a for a in range(q) if all((a+r*GAP) % q for r in ALL)} == {residue}
    assert PIVOT % (17*19) == 301
    for r, q in [(-10, 17), (6, 19), (-U, 17), (14*U, 19), (-V, 19), (14*V, 17)]:
        assert (301+r*GAP) % q == 0
        # Exclude a preceding value equal to q itself.
        assert (q-r*GAP) < 7*GAP+2 or (q-r*GAP) % 323 != 301

    # The simultaneous ceiling of 15, 14, 14 is attainable modulo
    # every finite set of primes. Construct a CRT witness up to 41.
    largest = ALL | {-9, -8, 13*V}
    assert len(largest) == 41
    center, period = 0, 1
    for q in primes_through(len(largest)):
        options = allowed(largest, q)
        assert options
        center += period*((min(options)-center)*pow(period, -1, q) % q)
        period *= q
    assert all(gcd(center+r*GAP, period) == 1 for r in largest)
    print("Local 41-position witness", center, "mod", period)

    # Enumerate the minimum additions to the original thirteen that
    # force both positive breaks at index 6 and 14U modulo 19.
    missing = set(range(19)) - {r % 19 for r in ORIGINAL} - {6}
    assert missing == set(range(7, 12))
    extra = ALL - ORIGINAL
    groups = [[r for r in extra if r % 19 == residue] for residue in sorted(missing)]
    assert [len(group) for group in groups] == [2, 2, 2, 1, 1]
    assert groups[-2:] == [[11*V], [13*U]]
    count = sum({r % 19 for r in subset} == missing for subset in combinations(extra, 5))
    assert count == prod(map(len, groups)) == 8
    for removed in (13*U, 11*V):
        enlarged = (ALL - {removed}) | {6, 14*U}
        assert all(allowed(enlarged, q) for q in primes_through(len(enlarged)))
    print("Five-mark proofs modulo 19", count)


def intersection_law(m, n, common, first, second):
    """Exact overlap law via factorial moments, verified by conditioning."""
    # Each fixed r-subset of the common sites must be marked in both draws.
    moments = [Fraction(comb(common, r)*comb(first, r)*comb(second, r),
                        comb(m, r)*comb(n, r)) for r in range(min(first, second, common)+1)]
    law = [sum((-1)**(r-j)*comb(r, j)*moments[r] for r in range(j, len(moments)))
           for j in range(len(moments))]
    assert sum(law) == 1 and min(law) >= 0
    # Condition on the number of shared eligible sites picked by draw one.
    for j, probability in enumerate(law):
        ways = sum(comb(common, h)*comb(m-common, first-h)*comb(h, j)*comb(n-h, second-j)
                   for h in range(min(common, first)+1))
        assert probability == Fraction(ways, comb(m, first)*comb(n, second))
    return moments[1], law


def overlay():
    left, right = picture(U), picture(V)
    assert (len(left), len(right)) == (48, 47)
    assert CROSS <= left & right and len(CROSS) == 25
    shared = left & right & SIDE
    assert shared == {(8, 1), (8, 10), (12, 1), (12, 8)}
    for x, y in sorted(shared):
        print("Column, row, A, B", x+1, y+1, ANCHORS[x]+y*A, ANCHORS[x]+y*B)
    wheel = prod(primes_through(719))
    def available(step):
        return {(x, y) for x, y in SIDE if gcd(ANCHORS[x]+y*step, wheel) == 1}

    first, second = available(A), available(B)
    assert left-CROSS <= first and right-CROSS <= second
    sizes = len(first), len(second), len(first & second)
    assert sizes == (70, 61, 28)
    mean, law = intersection_law(*sizes, len(left-CROSS), len(right-CROSS))
    print("Expected matches and tail", mean, float(mean), float(sum(law[len(shared):])))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    verify(HITS)
    check_lines()
    residue_rules()
    overlay()
