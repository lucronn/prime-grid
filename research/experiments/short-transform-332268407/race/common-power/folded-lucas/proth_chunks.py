"""Bounds and small controls for shared binary shifts in Proth witnesses."""

from itertools import combinations, product
import json
from math import comb, gcd
from pathlib import Path


M = 332_192_752


def bound(shifts, bits, power=None, multiplier_bits=86):
    height = bits+(shifts-1).bit_length()
    if power is None:
        gap = multiplier_bits+1+2*height
        return shifts*gap*2**(shifts-1)
    gap = 2+multiplier_bits*(power-1)+power*height
    return shifts*gap*power**(shifts-1)


def excluded(bits, power=None):
    shifts = 1
    while bound(shifts, bits, power) < M:
        shifts += 1
    return shifts-1


def thresholds():
    assert 5**24*(6*2**27-5) < 2**86
    assert all(gcd(t, 2*M) == 1 for t in range(1, 86, 2))
    previous = json.loads(Path(__file__).with_name("lifts.json").read_bytes())
    nonsquares = next(row for row in previous["bounds"]
                      if row["family"] == "Proth" and row["lattice_multiple"] == 1)
    print("W, previous 64-bit modular exclusion, new exclusion")
    for depth, _, old in nonsquares["exclusions"]:
        if depth <= 8:
            print(2**depth, old, excluded(64, 2**depth))
    assert [excluded(64, w) for w in (2, 4, 8, 128)] == [17, 9, 6, 2]
    for bits in (1, 64, 150_000, 1_000_000):
        s = excluded(bits)
        print("Norm bits, shifts, bound, next bound", bits, s,
              bound(s, bits), bound(s+1, bits))


def check_minors(degree, dimension):
    """All distinct rows after deleting the m column and the zero shift."""
    rows = []
    for row in product(range(-degree, degree+1), repeat=dimension):
        if sum(x for x in row if x > 0) <= degree and -sum(x for x in row if x < 0) <= degree:
            rows.append(row)
    if dimension == 2:
        peak = max(abs(a*d-b*c) for (a, b), (c, d) in combinations(rows, 2))
    else:
        peak = max(abs(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))
                   for (a, b, c), (d, e, f), (g, h, i) in combinations(rows, 3))
    assert peak == degree**dimension
    print("Degree, minor size, tested, maximum", degree, dimension,
          comb(len(rows), dimension), peak)


def zero_clusters(terms, gap):
    """Check every separated group of (exponent, signed coefficient) pairs."""
    assert sum(abs(c) for _, c in terms) < 1 << gap
    count = subtotal = 0
    last = -gap-1
    for exponent, coefficient in sorted(terms):
        if exponent-last > gap:
            assert subtotal == 0
            count += 1
        subtotal += coefficient << exponent
        last = exponent
    assert subtotal == 0
    return count


def norm_example():
    # Scale a genuine representation by the same sparse signed denominator.
    assert 1063**2+2492**2 == 1+(7 << 20)
    shifts = (0, 10, 140, 150)
    terms = []
    for digits, offset, scale in (
        ((39, 1, -39, -1), 0, 1),
        ((444, 2, -444, -2), 0, 1),
        ((1, 0, -1, 0), 0, -1),
        ((1, 0, -1, 0), 20, -7),
    ):
        entries = [(e, a) for e, a in zip(shifts, digits) if a]
        for (e, a), (f, b) in product(entries, repeat=2):
            terms.append((offset+e+f, scale*a*b))
    gap = 3+1+2*(9+2)
    assert zero_clusters(terms, gap) == 3


def folded_example(power, high):
    """Expand a true root, optionally adding 2n to exercise high shifts."""
    k, m, q = 13, 20, 5
    n = 1+(k << m)
    x = pow(3, (n-1)//(2*power), n)
    assert pow(x, power, n) == n-1
    middle, low = divmod(q*x % n, 1 << 10)
    low += 2*high
    top = k*high
    p = low+(middle << 10)+(top << (m+1))
    assert p == q*x % n+2*high*n
    D = power-1+high
    terms = [(0, k**D*q**power)]
    for a in range(power+1):
        d, r = divmod(10*a, m)
        for t in range(power-a+1 if high else 1):
            assert t+d <= D
            coefficient = comb(power, a)*comb(power-a, t)
            coefficient *= low**(power-a-t)*middle**a*(2*top)**t
            coefficient *= (-1)**(t+d)*k**(D-t-d)
            terms.append((r, coefficient))
    quotient, rem = divmod(sum(c << e for e, c in terms), n)
    assert rem == 0
    terms.extend([(0, -quotient), (m, -k*quotient)])
    gap = 2+4*D+power*(13+(1+high).bit_length())
    assert zero_clusters(terms, gap) == 1


def two_shifts():
    """Exhaustive chunk checks by set membership, counting ordered formulas."""
    k, m, b = 13, 256, 4
    n = 1+(k << m)
    assert all(bound(2, 2, w, b) < m for w in (None, 2, 4))
    norms = ratios = 0
    for shift in range(1, 2*m+1):
        values = [a+(c << shift) for a, c in product(range(-3, 4), repeat=2)]
        squares = {v*v for v in values}
        sums = {x+y for x in squares for y in squares}
        assert all(n*r*r not in sums for r in values if r)
        norms += len(values)**2*sum(r != 0 for r in values)
        if shift < m+b:
            units = [v for v in values if gcd(v, n) == 1]
            for w in (2, 4):
                powers = {pow(v, w, n) for v in values}
                assert all(-pow(r, w, n) % n not in powers for r in units)
                ratios += len(values)*len(units)
    print("Excluded two-shift norm and modular formulas", norms, ratios)
    # Keep the same size bounds but allow a square multiplier.
    y = 3 << (m//2)
    square_case = 1+(9 << m)
    assert 1+y*y == square_case and y*y % square_case == square_case-1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    thresholds()
    for degree, dimension in ((2, 2), (2, 3), (4, 2), (8, 2)):
        check_minors(degree, dimension)
    norm_example()
    for power in (2, 4, 8, 128):
        for high in (0, 1):
            folded_example(power, high)
    two_shifts()
