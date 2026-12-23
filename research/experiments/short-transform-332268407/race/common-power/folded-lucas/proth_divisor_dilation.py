"""Compute dyadic divisor bits by sums of squares and repeated dilations."""
from fractions import Fraction
from itertools import combinations
from math import comb, gcd, isqrt, prod
from random import Random

from flint import fmpz, fq_default_ctx, fq_default_poly_ctx

from proth_divisor_order import M, Q, WIDTH, family, products
from proth_divisor_recurrence import CUTOFF, factor_table

SIZE = 1 << 20
SURVIVORS = 23_671_234
FIELD = fq_default_ctx(2, WIDTH, "z")
POLYS = fq_default_poly_ctx(FIELD)


def least_primes(limit):
    table = [0]*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if not table[p]:
            for n in range(p*p, limit+1, p):
                if not table[n]:
                    table[n] = p
    return table


def factor(n, table):
    terms = []
    while n > 1:
        p = table[n] or n
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        terms.append((p, e))
    return terms


def parity_tables():
    """No factoring or primality calls. Keep the source fixed within each pass."""
    bits = bytearray(SIZE+1)
    for x in range(1, isqrt(SIZE)+1, 2):
        for y in range(2, isqrt(SIZE-x*x)+1, 2):
            bits[x*x+y*y] ^= 1
    tables = {2: bits}
    visits = []
    for d in (2, 4, 8):
        target = bits.copy()
        steps = 0
        r = 3
        while r**d <= SIZE:
            jump = r**d
            for j in range(1, SIZE//jump+1, 4):
                target[j*jump] ^= bits[j]
                steps += 1
            r += 2
        tables[2*d] = bits = target
        visits.append(steps)
    return tables, visits


def check_tables(tables):
    table = least_primes(SIZE)
    positives = dict.fromkeys(tables, 0)
    powers = targets = primes = 0
    for n in range(1, SIZE+1, 4):
        if isqrt(n)**2 == n:
            continue
        factors = factor(n, table)
        powers += len(factors) == 1
        for d, bits in tables.items():
            count = prod(comb(d+e-1, e) for _, e in factors)
            assert count % (2*d) == d*bits[n]
            positives[d] += bits[n]
        assert tables[16][n] == (len(factors) == 1)
        if n % 24 != 17:
            continue
        power_of_two = (n-1) & (1-n)
        if (n-1)//power_of_two < power_of_two:
            targets += 1
            primes += not table[n]
            assert tables[16][n] == (not table[n])
    print("Table hits, odd prime powers including primes:", positives, powers)
    print("Proth-range tests at 17 mod 24, primes:", targets, primes)


def marked_table(limit, d):
    """Count marked factorizations using only whole-number stride operations."""
    bits = bytearray(limit+1)
    for a in range(2, limit+1, 3):
        bits[a] = 1
    weight = 1
    while weight < d:
        more = bits.copy()
        u = 2
        while u**weight <= limit:
            jump = u**weight
            for a in range(1, limit//jump + 1):
                more[a*jump] ^= bits[a]
            u += 1
        bits = more
        weight *= 2
    return bits


def cyclotomic(factors, d):
    count = 1
    for p, e in factors:
        order = 1
        while pow(p, order, 2*d) != 1:
            order *= 2
        if e % order:
            return 0
        count *= comb(d//order + e//order - 1, e//order)
    return count


def check_marking(tables):
    limit = 24_000
    table = least_primes(limit)
    total = split = 0
    for d in tables:
        marked = marked_table(limit, d)
        for n in range(17, limit, 24):
            assert marked[n] == tables[d][n]
            total += 1
            if n % (2*d) == 1:
                assert cyclotomic(factor(n, table), d) % (2*d) == d*marked[n]
                split += 1
    print("Marked comparisons, cyclotomic comparisons:", total, split)


def check_coordinates(tables):
    limit = 24_000
    counts = {d: bytearray(limit+1) for d in tables}
    for x in range(1, isqrt(limit)+1, 2):
        for y in range(2, isqrt(limit-x*x)+1, 2):
            common = gcd(x, y)
            for d in tables:
                counts[d][x*x+y*y] ^= 1
                root = isqrt(common)
                if root*root != common:
                    break
                common = root
    checks = 0
    for n in range(1, limit+1, 4):
        if isqrt(n)**2 != n:
            for d in tables:
                assert counts[d][n] == tables[d][n]
                checks += 1
    print("Coordinate comparisons:", checks)


def check_full_family(extra):
    """Test eighth powers without first restricting to sieve survivors."""
    factors = family()
    primes = least_primes(CUTOFF)
    trials = [p for p in range(2, CUTOFF+1) if not primes[p]] + sorted(extra)
    assert len(trials) == len(set(trials)) == 401
    for p in trials:
        modulus = p**8
        left = [pow(2, M, modulus)]
        right = [modulus-1]
        for a, b in zip(factors[:13], factors[13:]):
            left += [x*a % modulus for x in left]
            inverse = pow(b, -1, modulus)
            right += [x*inverse % modulus for x in right]
        assert set(left).isdisjoint(right)
    print("Eighth powers excluded on every label:", len(trials))

    # A prime times a square must pass the same quadratic tests as n.
    possible = [p for p in trials if p % 8 == 1]
    counts = [len(possible)]
    for ell in (3, 5, 7, 11, Q):
        assert all(a % ell == 1 for a in factors)
        residue = 1+pow(2, M, ell)
        possible = [p for p in possible if fmpz(p*residue).jacobi(ell) != -1]
        counts.append(len(possible))
    print("Possible prime squarefree parts after each fixed modulus:", counts)
    for p in possible:
        allowed = [a for a in factors if fmpz(p).jacobi(a) == 1]
        forbidden = -pow(2, -M, p) % p
        options = [h for h in products(allowed) if h % p == forbidden]
        initial = len(options)
        for ell in (13, 17, 19, 23, 29):
            options = [h for h in options
                       if fmpz(p*(1+h*pow(2, M, ell))).jacobi(ell) != -1]
        assert not options
        print("Prime, permitted factors, exact divisibility matches:", p,
              len(allowed), initial)


def tag(j):
    x = FIELD([(j >> i) & 1 for i in range(WIDTH)])
    cube = sum(int(bit) << i for i, bit in enumerate((x**3).to_list()))
    return j | (cube << WIDTH)


def recover(value):
    """Recover up to two nonzero labels. Larger sets may alias valid outputs."""
    s = FIELD([(value >> i) & 1 for i in range(WIDTH)])
    z = FIELD([(value >> (WIDTH+i)) & 1 for i in range(WIDTH)])
    if s.is_zero():
        return [] if z.is_zero() else None
    roots = POLYS([s.square() + z/s, s, FIELD.one()]).roots()
    if len(roots) != 2:
        return None
    return sorted(sum(int(bit) << i for i, bit in enumerate(x.to_list()))
                  for x, _ in roots if not x.is_zero())


def check_decoder(bits):
    rng = Random(1_619)
    factors = family()
    trials = 0
    for size in range(3):
        for _ in range(512 if size else 1):
            chosen = sorted(rng.sample(range(1, 1 << WIDTH), size))
            value = 0
            for j in chosen:
                h = prod(p for i, p in enumerate(factors) if j & (1 << i))
                label = ((h-1)//Q) % Q
                assert label == j
                value ^= tag(label)
            assert recover(value) == chosen
            trials += 1
    cases = [0, 0, 0]
    for m in range(8, 17, 2):
        for size in (1, 2):
            for subset in combinations((7, 13, 19), size):
                multipliers = products(subset)
                if max(multipliers) >= min(1 << m, SIZE >> m):
                    continue
                value = 0
                truth = []
                for j, h in enumerate(multipliers):
                    n = 1 + (h << m)
                    if bits[n]:
                        value ^= tag(j)
                    if j and pow(3, (n-1)//2, n) == n-1:
                        truth.append(j)
                assert recover(value) == truth
                cases[len(truth)] += 1
    print("Planted sets, actual small groups by hit count:", trials, cases)


def repeated_power_budget(excluded):
    """Upper bounds in the uniform-unit model. The tail includes all integers."""
    assert M + 3225 < 10*2**25 and CUTOFF > 2**10
    table = least_primes(SIZE)
    primes = [p for p in range(CUTOFF+1, SIZE+1) if not table[p] and p not in excluded]
    scale = 1 << 150
    for d in (2, 4, 8):
        rounded = sum(1 + scale//((p-1)*p**(d-1)) for p in primes)
        tail = Fraction(SIZE+1, SIZE*(d-1)*SIZE**(d-1))
        total = Fraction(rounded, scale)+tail
        if d == 2:
            # Cover every square multiplier, charging the prime cofactor
            # assumption only for y <= 2^64.
            z = total/(1-Fraction(1, CUTOFF**2))
            risk = SURVIVORS*(z/(1-z)/10**7 + Fraction(67, 1 << 64))
        else:
            risk = SURVIVORS*total
        print("Power, remaining primes through 2^20, risk ceiling:", d,
              len(primes), f"{float(risk):.10g}")
        if d == 8:
            skipped = sum(1 + scale//((p-1)*p**7) for p in excluded
                          if CUTOFF < p <= SIZE)
            full = (1 << WIDTH)*(total + Fraction(skipped, scale))
            assert full < Fraction(403365, 10**22)
            print("Full family ceiling:", f"{float(full):.10g}")
    print("Selector allowance per remaining candidate:", 27_022_998/SURVIVORS)


if __name__ == "__main__":
    signals, visits = parity_tables()
    print("Extra input lookups at each dilation stage:", visits)
    check_tables(signals)
    check_marking(signals)
    check_coordinates(signals)
    check_decoder(signals[8])
    more_primes = set(factor_table())
    check_full_family(more_primes)
    repeated_power_budget(more_primes)
