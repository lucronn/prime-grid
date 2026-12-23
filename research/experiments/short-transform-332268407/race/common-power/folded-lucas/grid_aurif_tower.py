"""Check the 5-power character, small proofs, and the signed parameter grid."""

from collections import Counter, defaultdict
from hashlib import sha256
from math import gcd
from statistics import median
from time import process_time

import numpy as np
from flint import ctx, fmpz, nmod_poly
from gmpy2 import mpz, powmod

from grid_aurif_quintic import label, prediction


def symbol(m, sign):
    """Compute the residue symbol in characteristic three in two ways."""
    d = 5 * m
    exponent = (3 ** (4 * m) - 1) // d
    # Use sparse Frobenius products in F_3[X]/(X^d-1).
    a = np.zeros(d, dtype=np.int16)
    a[0] = 1
    power = 1
    coeff = sign
    remaining = exponent
    while remaining:
        remaining, digit = divmod(remaining, 3)
        for _ in range(digit):
            b = np.roll(a, power)
            change = (np.roll(b, m) + np.roll(b, -m)
                      - np.roll(b, 2*m) - np.roll(b, -2*m))
            a = (a + coeff * change) % 3
        power = 3 * power % d
        coeff = -coeff
    # Modulo Phi_d, a top-block monomial is minus four lower monomials.
    residue = (a[:4*m].reshape(4, m) - a[4*m:]) % 3
    indices = np.flatnonzero(residue)
    if len(indices) == 1:
        j = int(indices[0])
        assert residue.flat[j] == 1
    else:
        assert len(indices) == 4
        offset = int(indices[0])
        assert np.all(residue[:, offset] == 2)
        j = 4*m + offset

    # Independent direct polynomial exponentiation in F_3[X]/Phi_d.
    x = nmod_poly([0, 1], 3)
    z = x**m
    phi = z**4 + z**3 + z**2 + z + 1
    s = z + z**4 - z**2 - z**3
    assert pow(1 + sign*s*x, exponent, phi) == pow(x, j, phi)
    assert j % 5 == (4 if sign == 1 else 2)
    return j, -j * pow(4, -1, d) % d


def tower_check(k, a, b, sign, symbols):
    """Apply the comparison directly and also check a full-order witness."""
    assert k >= 1 and a >= 2 and b >= k and sign in (-1, 1)
    m = 5**(k-1)
    d = 5*m
    c = (mpz(sign) << a) * 5**b
    base = 5*c*c
    t = 5**((m-1)//2) * c**m
    x = abs(t)
    n = label(t)
    assert n % 12 == 5 and base**m == 5*x*x
    assert (n-1) % (2*d) == 0
    w = symbols[k, 1 if c % 3 == 1 else -1][1]
    test = powmod(3, (n-1)//(2*d), n) == -powmod(base, w, n) % n
    ordinary = powmod(3, (n-1)//10, n) == prediction(t)
    assert test == ordinary
    witness = powmod(3, (n-1)//(5*x), n)
    strong = powmod(witness, 5*x, n) == 1 and all(
        gcd(powmod(witness, 5*x//p, n) - 1, n) == 1 for p in (2, 5)
    )
    assert test == strong
    return n, test


def controls(symbols):
    counts = Counter()
    for a in range(2, 33):
        for b in range(1, 7):
            for sign in (-1, 1):
                n, result = tower_check(1, a, b, sign, symbols)
                assert bool(fmpz(int(n)).is_prime()) == result
                counts[result] += 1
    print("FLINT controls", counts)
    cases = [(1, 10, 1, -1), (1, 11, 1, -1), (1, 40, 2, 1),
             (2, 34, 2, -1), (2, 80, 8, 1), (3, 61, 4, -1)]
    for k, a, b, sign in cases:
        n, accepted = tower_check(k, a, b, sign, symbols)
        assert accepted
        m = 5**(k-1)
        h = 5**(b*m + (m-1)//2)
        assert (h << (a*m))**2 >= 9*h**7
        print("Verified", k, a, b, sign, n.bit_length(), "bits")
    bad, accepted = tower_check(1, 11, 1, 1, symbols)
    assert not accepted and bad % (11*31) == 0
    print("Rejected opposite sign", bad)
    # Check every label of the second small sweep independently.
    for a in range(2, 20):
        for sign in (1, -1):
            value, accepted = tower_check(2, a, 2, sign, symbols)
            assert bool(fmpz(int(value)).is_prime()) == accepted
            assert not accepted
    return n


def timing(n):
    # Alternate order between repetitions to reduce clock and thermal bias.
    times = defaultdict(list)
    for repeat in range(10):
        divisors = [2, 10, 250]
        if repeat % 2:
            divisors.reverse()
        for d in divisors:
            exponent = (n-1)//d
            start = process_time()
            residue = powmod(3, exponent, n)
            elapsed = process_time() - start
            assert powmod(residue, d//2, n) == n-1
            times[d].append(1000 * elapsed)
    for d, values in times.items():
        print("Divisor, binary squarings, median CPU ms", d,
              ((n-1)//d).bit_length()-1, round(median(values), 3))


WIDTH = 512
ROWS = range(5, 16_300)
M = 625


def grid_bounds():
    # Integer-only bounds for all labels, including the negative sign.
    assert (5**312).bit_length() == 725
    assert 132876*M+724 == 83_048_224
    assert (132876+WIDTH)*M+725 == 83_368_225
    assert 5**1000 < 2**2322 and 5**187 < 2**435
    assert M*ROWS[-1]+312 == 10_187_187
    assert 2*83_048_224 - 7*(10_187*2322+435) - 4 == 513_901
    assert 4*83_048_224+4 == 332_192_900
    assert 4*83_368_225+5 < 333_473_000
    assert mpz(10)**1_000_000 < mpz(2)**3_321_929
    assert mpz(2)**3_334_730 < mpz(10)**1_003_854


def first_columns():
    power = 5**ROWS[0]
    for _ in ROWS:
        yield 132876 - (power.bit_length()-1)
        power *= 5


def squarings(starts, mask):
    """Enclose the leading term with 128 significant bits and directed rounding."""
    scale = 5**2500
    lower = upper = 5**(2500*ROWS.start + 1245)
    shift = 0
    savings = Counter()
    least = []
    most = []
    for first, row in zip(starts.tolist(), mask):
        drop = lower.bit_length() - 128
        lower >>= drop
        upper = ((upper-1) >> drop) + 1
        shift += drop
        lengths = []
        for multiplier in (1, 3125):
            # The three smaller terms together change the leading term
            # by less than 2^-90 in relative value, for either sign.
            lo = multiplier*lower
            hi = multiplier*upper
            lo -= (lo >> 90) + 1
            hi += (hi >> 90) + 1
            assert lo.bit_length() == hi.bit_length()
            lengths.append(lo.bit_length() + shift)
        columns = np.flatnonzero(row)
        if len(columns):
            weights = len(columns) + int(np.count_nonzero(row == 3))
            savings[lengths[1]-lengths[0]] += weights
            least.append(2500*(first+int(columns[0])) + lengths[0]-2)
            most.append(2500*(first+int(columns[-1])) + lengths[0]-2)
        lower *= scale
        upper *= scale
    print("Binary squarings per survivor, min and max", min(least), max(most))
    print("Saved squarings and survivor counts", savings)
    print("Weighted mean saved", sum(k*n for k, n in savings.items()) / savings.total())


def strike(mask, starts, q):
    """Bucket the starting values, then walk polynomial roots backwards."""
    roots = nmod_poly([1, 5, 15, 25, 25], q).roots()
    period = (q-1)//M
    twos = np.array([pow(2, M*i, q) for i in range(period)], dtype=np.int64)
    fives = np.array([pow(5, 312+M*i, q) for i in range(period)], dtype=np.int64)
    leading = twos[starts % period] * fives[np.arange(ROWS.start, ROWS.stop) % period] % q
    buckets = defaultdict(list)
    for row, t in enumerate(leading.tolist()):
        buckets[t].append(row)
    inverse = pow(2, -M, q)
    hit = False
    for root, multiplicity in roots:
        assert multiplicity == 1 and label(int(root)) % q == 0
        target = int(root)
        for col in range(WIDTH):
            for value, keep in ((target, 2), (q-target, 1)):
                rows = buckets.get(value)
                if rows:
                    mask[rows, col] &= keep
                    hit = True
            target = target * inverse % q
    return hit


def check_large_rejections(symbols):
    """Check both branches on known composite labels in the first row."""
    b = ROWS.start
    for a, q in ((132865, 37501), (132872, 318751)):
        assert fmpz(q).is_prime() and gcd(a, 2*b+1) == 1
        # To divide an exponent by 6250 exactly, retain its residue
        # modulo 6250 times the period of the base-3 power.
        modulus = 6250 * (q-1)
        c = pow(2, a, q*modulus) * 5**b % (q*modulus)
        t = pow(5, 312, q*modulus) * pow(c, M, q*modulus) % (q*modulus)
        n = label(t)
        assert n % q == 0
        exponent, remainder = divmod((n-1) % modulus, 6250)
        assert remainder == 0
        w = symbols[5, (-1)**(a+b)][1]
        lhs = pow(3, exponent, q)
        rhs = -pow(5*c*c, w, q) % q
        assert lhs != rhs
        print("Rejected a, q, w, lhs, rhs", a, q, w, lhs, rhs)


def initial_mask(starts):
    mask = np.full((len(ROWS), WIDTH), 3, dtype=np.uint8)
    # A prime p other than 5 dividing 2b+1 strikes every a divisible by p.
    for p in range(3, 2*ROWS[-1]+2, 2):
        if p == 5 or not fmpz(p).is_prime():
            continue
        for b in range(p//2, ROWS.stop, p):
            if b >= ROWS.start:
                row = b-ROWS.start
                mask[row, -starts[row] % p::p] = 0
    assert sha256(mask).hexdigest() == "02145b75cce88605a6c66a0ac30a4c8defc3c75ee478205e3aed8de0b6045e7b"
    return mask


def grid():
    grid_bounds()
    starts = np.fromiter(first_columns(), dtype=np.int64)
    mask = initial_mask(starts)
    print("Per sign before and after algebraic exclusion", mask.size, np.count_nonzero(mask))
    primes = [q for q in range(6251, 1_000_001, 6250) if fmpz(q).is_prime()]
    hits = sum(strike(mask, starts, q) for q in primes)
    print("Primes and striking primes", len(primes), hits)
    counts = np.bincount(mask.ravel())
    print("Mask counts", counts.tolist())
    print("Positive, negative, total", counts[1]+counts[3], counts[2]+counts[3],
          counts[1]+counts[2]+2*counts[3])
    assert sha256(mask).hexdigest() == "d927499b08a1789f6edd93502dee77804ae0d7f5d2a14b17def57f704c8d0f08"
    squarings(starts, mask)
    # Direct substitution at corners and throughout the grid.
    for row in [0, len(ROWS)-1, *range(17, len(ROWS), 137)]:
        b = ROWS[row]
        for i in (0, row % WIDTH, WIDTH-1):
            a = int(starts[row]) + i
            common = gcd(a, 2*b+1)
            while common % 5 == 0:
                common //= 5
            expected = 0
            if common == 1:
                for bit, sign in ((1, 1), (2, -1)):
                    if all(label(sign*pow(2, a*M, q)*pow(5, b*M+312, q)) % q
                           for q in primes):
                        expected |= bit
            assert mask[row, i] == expected


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    table = {(k, s): symbol(5**(k-1), s) for k in range(1, 6) for s in (1, -1)}
    print("Symbols and exponents", table)
    assert table[5, 1] == (654, 1399) and table[5, -1] == (1647, 1932)
    large_control = controls(table)
    print("Symbol and control CPU seconds", process_time()-started)
    started = process_time()
    grid()
    check_large_rejections(table)
    print("Grid CPU seconds", process_time()-started)
    timing(large_control)
