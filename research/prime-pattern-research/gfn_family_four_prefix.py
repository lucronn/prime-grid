"""Check rotated prefix collisions for the public C = 4z^4 prime certificates."""

from argparse import ArgumentParser
from bisect import bisect_left
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement
from math import gcd, prod
from mmap import ACCESS_READ, mmap
from pathlib import Path
from struct import Struct


N = 1 << 21
LIMIT = (4*N).bit_length()-1
LIVE = 4_093_353
DIGEST = "ec6b21b0d6198ca82ab34bc21aa6dfbe4373159a76f505e37976b96b2fabc04c"
WORD = Struct("<Q")
# The full ranges before the 2,675-key selection in gfn_family_four_even.axes.
AXES = ((805000, 838956), (732181, 763064))


def odd_primes(value):
    """Distinct odd prime divisors by trial division, including the last one."""
    value //= value & -value
    p = 3
    while p*p <= value:
        if value % p == 0:
            yield p
            while value % p == 0:
                value //= p
        p += 2
    if value > 1:
        yield value


def smooth(primes, high):
    if not primes:
        yield 1
        return
    p, *tail = primes
    power = 1
    while power <= high:
        for other in smooth(tail, high//power):
            yield power*other
        power *= p


def enumerate_support(modulus, low, high, present):
    """Test all z in the strip with permitted prime support, independent of axes."""
    primes = [p for p in odd_primes(modulus) if p != 3]
    found = set()
    for odd in smooth(primes, high):
        for shift in range(7):
            z = odd << shift
            if low <= z <= high and present(z):
                found.add(z)
    return found


def axis_support(modulus, present):
    """The odd part of each key divides modulus^8 iff all its primes occur."""
    power = modulus**8
    selected = []
    for lo, hi in AXES:
        assert hi < 5**9
        selected.append([x for x in range(lo, hi+1)
                         if x % 3 and x % 16 and power % (x//(x & -x)) == 0])
    left, right = selected
    return {x*y for x in left for y in right if present(x*y)}


def index_probability(z, modulus):
    """Upper bound before requiring side passes, only for a uniform nonsquare."""
    sides = []
    for p in odd_primes(z):
        assert modulus % p == 0
        power = p
        while power < 1 << 37:
            power *= p
        assert power <= p**16 and power//p < 1 << 37
        sides.append(power)
    assert 1 <= len(sides) <= 9
    w = prod(sides)
    return Fraction(gcd(w, modulus), w)


def census(data):
    assert len(data) == LIVE*WORD.size and sha256(data).hexdigest() == DIGEST

    def read(index):
        return WORD.unpack_from(data, index*WORD.size)[0]

    low, high = read(0), read(LIVE-1)

    def present(z):
        index = bisect_left(range(LIVE), z, key=read)
        return index < LIVE and read(index) == z

    def check(modulus):
        bases = enumerate_support(modulus, low, high, present)
        assert bases == axis_support(modulus, present)
        return bases

    minimum = next((r, min(hits)) for r in range(1, 56, 2) if (hits := check(r)))
    assert minimum == (55, 629_105_468_750)
    print("Minimum odd radical and first z", *minimum)
    counts = {}
    union = set()
    risks = {-1: Fraction(0), 1: Fraction(0)}
    for gap in range(1, LIMIT+1):
        for sign in (-1, 1):
            modulus = (1 << gap)+sign
            hits = check(modulus)
            if not hits:
                continue
            counts[gap, sign] = len(hits)
            assert union.isdisjoint(hits)
            union.update(hits)
            risks[sign] += sum(index_probability(z, modulus) for z in hits)
            print("Gap, sign, count, first z", gap, sign, len(hits), min(hits))

    assert counts == {(12, -1): 4, (14, 1): 2, (16, -1): 1,
                      (18, -1): 1, (18, 1): 5, (20, -1): 13}
    assert len(union) == 26
    first_gap = min(gap for gap, _ in counts)
    print("Union, excluded, maximum remaining updates", len(union), LIVE-len(union),
          LIMIT-first_gap)
    print("Uniform nonsquare upper sums, difference and sum", float(risks[-1]), float(risks[1]))
    assert risks[-1] < Fraction(173531, 10**25) and risks[1] < Fraction(46202, 10**35)
    stress = check((1 << (LIMIT+1))-1)
    assert len(stress) == 59
    print("Extra rotation bit, gap 24 difference controls", len(stress))


def certify(q, primes):
    """Full predecessor certificate using independent bases other than three."""
    rest = q-1
    for p in primes:
        assert rest % p == 0
        while rest % p == 0:
            rest //= p
        assert any(pow(a, q-1, q) == 1 and gcd(pow(a, (q-1)//p, q)-1, q) == 1
                   for a in range(4, 64))
    assert rest == 1


def recodings(exponent, width):
    """Recover every possible predecessor by undoing a signed binary update."""
    states = {exponent}
    for k in range(exponent.bit_length()+1):
        scale = 1 << k
        radius = width*(scale-1)
        lower = -((radius-exponent)//scale)
        upper = (exponent+radius)//scale
        assert states == set(range(lower, upper+1))
        for state in sorted(states):
            yield k, state
        states = {(state-digit)//2 for state in states for digit in range(-width, width+1)
                  if (state-digit) % 2 == 0}


def example(z, side_power, width):
    n = 4
    radix = 4*z**4
    m = radix**n
    q = m+1
    factors = list(odd_primes(z))
    certify(q, [2, *factors])
    radical = prod(factors)
    w = radical**side_power
    exponent, remainder = divmod(m, 2*w)
    assert remainder == 0
    h = pow(3, exponent, q)
    assert pow(h, w, q) == q-1
    sides = all(pow(h, w//p**side_power, q) != q-1 for p in factors)

    order = m
    for p in factors:
        while order % p == 0 and pow(3, order//p, q) == 1:
            order //= p
    index = m//order
    assert sides == (w//radical % index == 0)
    a = (exponent & -exponent).bit_length()-1
    odd = exponent >> a
    assert 4*width < odd
    limit = (4*n).bit_length()-1
    root = z*(pow(radix, n//4, q)-pow(radix, 3*n//4, q)) % q
    rotations = {pow(root, j, q) for j in range(8*n)}
    assert pow(root, 4, q) == radix and len(rotations) == 8*n and order % (8*n) == 0

    positions = list(recodings(exponent, width))
    exponents = {value for _, value in positions}
    values = {u: pow(3, u, q) for u in exponents}
    orbits = {u: {pow(3, u, q)*r % q for r in rotations}
              for u in exponents | {-v for v in exponents}}
    tests = failures = 0
    hits = {-1: 0, 1: 0}
    for (k, u), (ell, v) in combinations_with_replacement(positions, 2):
        for sign in (-1, 1):
            delta = u+sign*v
            if delta == 0:
                continue
            tests += 1
            match = values[u] in orbits[-sign*v]
            assert match == (delta % (order//(8*n)) == 0)
            if not match:
                continue
            hits[sign] += 1
            gap = ell-k
            modulus = (1 << gap)+sign
            if not sides:
                failures += int(modulus % radical != 0)
                continue
            assert k < ell <= limit
            assert delta == (odd << (a-ell))*modulus
            assert modulus % radical == 0 and index*modulus % w == 0
    print("z, side power, digit bound, index, side pass, comparisons, differences, sums, exceptions",
          z, side_power, width, index, sides, tests, hits[-1], hits[1], failures)
    return tests, hits[-1], hits[1], failures


def controls():
    # On z=115 the first side choice fails even though the modulus is prime.
    # Raising both side powers restores the certificate and the implication.
    rows = [example(z, power, width) for z, power in
            ((14, 1), (20, 1), (40, 1), (65, 2), (115, 1), (115, 2))
            for width in (1, 3)]
    assert all(row[3] > 0 for row in rows[8:10])
    assert all(row[3] == 0 for row in rows[:8]+rows[10:])
    assert all(sum(row[i] for row in rows[:8]) > 0 for i in (1, 2))
    print("Total comparisons", sum(row[0] for row in rows))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="published 40-bit live.bin")
    with parser.parse_args().live.open("rb") as source:
        with mmap(source.fileno(), 0, access=ACCESS_READ) as mapped:
            census(mapped)
    controls()
