"""Can two candidates use the same forward input field after a common power?"""

from itertools import combinations, product
from math import gcd, prod

from flint import arb, ctx
from gmpy2 import mpz

from gfn_discovery_parity_grid import HIGH, LOW, N, PRIMES, VARIABLE
from gfn_family_power import CORE, LINE, divide


FIELDS = tuple(q for q in PRIMES if CORE % q == 0 or q not in VARIABLE)
WIDTH = 8


def options(digit, base, q):
    # If Z and y represent the same value, Z=y+(J-base)h, |h|<=2.
    # Treat the two adjacent carries independently, granting extra choices.
    return {z % q for before, here in product(range(-2, 3), repeat=2)
            if abs(z := digit + before - base*here) <= base}


def digits(d, exponent):
    # Rotate one place to change the physical scale from 1/d to CORE.
    base = d*CORE
    value = CORE*pow(3, exponent, base**WIDTH) % base**WIDTH
    low = []
    for _ in range(WIDTH):
        value, digit = divmod(value, base)
        low.append(digit)
    return low


def planes(d, low, q):
    base = d*CORE
    return [options(x, base, q) for x in low], options(0, base, q)


def could_match(first, second, q, rotations):
    a, zero_a = first
    b, zero_b = second
    if rotations:
        # At offsets WIDTH through N-WIDTH, all of one low block
        # lands in the other's zero half. The zero sets are symmetric.
        if all(x & zero_b for x in a) or all(y & zero_a for y in b):
            return True
        offsets = range(1-WIDTH, WIDTH)
    else:
        offsets = (0,)
    for offset in offsets:
        for sign in (-1, 1):
            for i in range(min(0, -offset), WIDTH-max(0, offset)):
                j = i+offset
                x = a[i] if i >= 0 else zero_a
                y = b[j] if j >= 0 else zero_b
                # A negative index is on the negated wrap. Its options
                # are symmetric, so its sign has no effect.
                if not any(sign*z % q in y for z in x):
                    break
            else:
                return True
    return False


def check_positions(head):
    assert len(FIELDS) == 11 and prod(p for p in FIELDS if CORE%p == 0) == CORE
    assert N == 2**21 and 2**158 < LOW <= min(LINE)*CORE
    assert max(LINE)*CORE <= HIGH < 2**159 and CORE > 2**149
    assert 3**100 < 2**159
    pairs = list(combinations(LINE, 2))
    assert len(pairs) == 78
    for step in range(28):
        t = head >> (28-step)
        limit = N//2-2 if step <= 26 else N-2
        # CORE * 3^t < (d CORE)^limit. Above this block y vanishes.
        assert 159*((t+99)//100+1) < 158*limit
        low = {d: digits(d, t) for d in LINE}
        possible = [0, 0]
        for q in FIELDS:
            images = {d: planes(d, low[d], q) for d in LINE}
            assert all(could_match(z, z, q, step <= 26) for z in images.values())
            for d, e in pairs:
                if could_match(images[d], images[e], q, step <= 26):
                    possible[int(CORE%q == 0)] += 1
        print("Step, exponent, compatible fixed and variable planes", step, t, *possible)
        if t <= 5:
            assert possible == [6*len(pairs), 5*len(pairs)]
        if step >= 4:
            assert sum(possible) == 0


def two_positions():
    """Independent replay. A nonzero offset sends one second digit to zero or digit 0."""
    with ctx.workprec(192):
        length = (N-2)*arb(CORE).log()/arb(2).log()
        head = int((arb(2)**(length-length.floor()+28)).floor().unique_fmpz())
    assert head == 414799978

    def choices(value, base, q):
        # Enlarge even further by dropping the digit magnitude filter.
        return {(value+e+j*base) % q for e, j in product(range(-2, 3), repeat=2)}

    def distinct(left, right, q):
        return all(v not in right and -v % q not in right for v in left)

    cases = 0
    for step in range(3, 28):
        exponent = head >> (28-step)
        for q in FIELDS:
            first, second = {}, {}
            for d in LINE:
                base = d*CORE
                hi, lo = divmod(pow(3, exponent, d*base), d)
                first[d] = choices(CORE*lo, base, q) | choices(0, base, q)
                second[d] = choices(hi, base, q)
            for d, e in combinations(LINE, 2):
                assert distinct(second[d], second[e], q)
                if step < 27:
                    assert distinct(second[d], first[e], q)
                    assert distinct(second[e], first[d], q)
                cases += 1
    print("Two-position independent exclusions", cases)


def small_checks():
    # Include every signed digit vector in three tiny negacyclic rings.
    checked = 0
    for base, n in ((2, 4), (4, 4), (6, 2)):
        modulus = base**n+1
        counts = {}
        for row in product(range(-base, base+1), repeat=n):
            y = sum(z*base**j for j, z in enumerate(row)) % modulus
            counts[y] = counts.get(y, 0)+1
            if y == modulus-1:
                y = -1
            for z in row:
                if y < 0:
                    digit, y = -1, 0
                else:
                    y, digit = divmod(y, base)
                assert z%17 in options(digit, base, 17)
            checked += 1
        assert len(counts) == modulus and max(counts.values()) <= 5**n

    cases = 0
    for base, n, w in ((10, 2, 5), (14, 2, 7), (20, 2, 5), (4, 4, 1)):
        p = base**n+1
        assert all(p%k for k in range(2, p))
        e = divide(p-1, 2*w)
        roots = [3*pow(v, 2*w, p) % p for v in range(1, p)]
        assert all(pow(z, e, p) == pow(3, e, p) for z in roots)
        for t in range(1, e+1):
            assert len({pow(z, t, p) for z in roots}) == e//gcd(e, t)
            cases += 1
    print("Small vectors and witness support counts", checked, cases)


def prefix_bound(odd):
    """Certify all strict prefixes using an aligned all-zero byte test."""
    assert odd.bit_length() < 2**29-N and (odd >> (odd.bit_length()-29)) == 414799978
    for q in FIELDS:
        if CORE % q:
            continue
        cube = q**3
        quotient = divide(odd, cube)
        length = (quotient.bit_length()+7)//8
        run = (cube.bit_length()-1-7)//8
        assert run >= 10
        data = quotient.to_bytes(length, "little")
        assert data.find(bytes(run)) < 0
        print("q, quotient bytes and excluded zero byte run", q, length, run)
        del quotient, data
    # Grant any pair of time indices, rotations and choices of a field.
    assert 78*(2**29)**2*(2*N)**2*11 < 2**114
    assert (2*HIGH)//min(FIELDS)+1 < 2**131 and min(FIELDS)**6 > 2*HIGH
    # Each positive strict prefix has gcd with odd at most CORE^2.
    print("Strict-prefix one-plane exclusion bits", 149*(N-4)-134*N-114)
    # For every prefix t<=T, E/gcd(E,t) >= E/T.
    assert 229**4 > 2**31 and (2**37*638)**2 < 2**94
    print("Whole common power six-plane exclusion bits", 31*N//4-94-3*N-114)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    small_checks()
    check_positions(414799978)
    two_positions()
    prefix_bound(divide(mpz(CORE)**N, CORE**2))
