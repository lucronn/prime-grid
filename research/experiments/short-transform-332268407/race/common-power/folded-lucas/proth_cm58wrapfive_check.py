"""Independent full rational matrix checks for the multiplier-five resolvent."""

from fractions import Fraction
from math import prod
from time import process_time


def valuation(value):
    assert value > 0
    return (value & -value).bit_length()-1


def prime_factors(n):
    factors = set()
    p = 2
    while p*p <= n:
        while n % p == 0:
            factors.add(p)
            n //= p
        p += 1
    if n > 1:
        factors.add(n)
    return factors


def cycles(size):
    seen = bytearray(size)
    orbits = []
    for start in range(size):
        if seen[start]:
            continue
        orbit = []
        point = start
        while not seen[point]:
            seen[point] = 1
            orbit.append(point)
            point = 3*point % size
        assert point == start
        orbits.append(orbit)
    return orbits


def solve(size, m, bits, anchors):
    """Sparse Gaussian elimination in ordinary residue order, without orbit data."""
    scale = 1 << (m+2)
    rows = [{j: Fraction(1)} for j in range(size)]
    for j in range(size):
        row = rows[3*j % size]
        row[j] = row.get(j, Fraction(0))-5
    rhs = [Fraction(-scale if j in anchors else 0) for j in range(size)]
    determinant = Fraction(1)
    for j, row in enumerate(rows):
        pivot = row.pop(j)
        assert pivot
        determinant *= pivot
        rhs[j] /= pivot
        for column in row:
            row[column] /= pivot
        for i in range(j+1, size):
            lower = rows[i]
            entry = lower.pop(j, None)
            if entry is None:
                continue
            rhs[i] -= entry*rhs[j]
            for column, value in row.items():
                lower[column] = lower.get(column, 0)-entry*value
    for j in reversed(range(size)):
        for column, coefficient in rows[j].items():
            rhs[j] -= coefficient*rhs[column]

    modulus = scale << bits
    assert all(value.denominator % 2 for value in rhs)
    y = [value.numerator*pow(value.denominator, -1, modulus) % modulus
         for value in rhs]
    for j in range(size):
        i = 3*j % size
        target = -scale if i in anchors else 0
        assert rhs[i]-5*rhs[j] == target
        assert (y[i]-5*y[j]-target) % modulus == 0
    assert determinant.denominator == 1
    return y, determinant.numerator


def individual():
    tested = []
    primes = []
    for n in range(17, 1000, 24):
        m = valuation(n-1)
        k = (n-1) >> m
        if k >= 1 << m:
            continue
        factors = prime_factors(n)
        prime = factors == {n}
        bits = m+2 if prime else m-max(valuation(p-1) for p in factors)
        assert bits > 0
        y, det = solve(n, m, bits, {1})
        assert y[1] % 2 == int(prime)
        orbits = cycles(n)
        assert det == prod(1-5**len(orbit) for orbit in orbits)
        orbit = next(orbit for orbit in orbits if 1 in orbit)
        assert {x for x, value in enumerate(y) if value % 2} == (
            set(orbit) if prime else set())
        normalizer = (5**(1 << m)-1) >> (m+2)
        expected = (n-1)//len(orbit) if prime else 0
        assert k*normalizer*y[1] % (1 << bits) == expected
        tested.append(n)
        if prime:
            primes.append(n)
    print("Labels, primes, rows", tested, primes, sum(tested))


def mixed():
    labels = (17, 209)
    size = prod(labels)
    m = 4
    bits = 3
    assert prime_factors(17) == {17} and prime_factors(209) == {11, 19}
    assert all(valuation(n-1) == m for n in labels)
    anchors = {size//n for n in labels}
    y, det = solve(size, m, bits, anchors)
    normalizer = (5**(1 << m)-1) >> (m+2)
    scores = [normalizer*((n-1) >> m)*y[size//n] % (1 << bits) for n in labels]
    assert scores == [1, 0]
    orbits = cycles(size)
    assert det == prod(1-5**len(orbit) for orbit in orbits)
    assert all(len(anchors.intersection(orbit)) <= 1 for orbit in orbits)

    # Every orbit gets one source. Trial division predicts every output bit.
    sources = {orbit[0] for orbit in orbits}
    all_y, all_det = solve(size, m, bits, sources)
    assert all_det == det
    assert all(value % 2 == int(x % 17 != 0) for x, value in enumerate(all_y))
    print("Product, scores, cycles, odd entries, determinant valuation",
          size, scores, len(orbits), sum(y % 2 for y in all_y), valuation(abs(det)))


if __name__ == "__main__":
    start = process_time()
    individual()
    mixed()
    print("Total CPU", process_time()-start)
