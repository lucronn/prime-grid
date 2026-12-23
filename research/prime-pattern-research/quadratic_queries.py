"""Reduced convolution, weighted recovery, and exact cost checks for quadratic_band.md."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import comb, isqrt, log2
from time import process_time

from flint import ctx, fmpz_mod_poly_ctx

from absorption_moments import fields, reduced_rows

SIZE = 2**26
LIVE = 13_332_059
SMALL = 13_631_489
RAW = 67_108_879
BITS = 332_192_870


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def thresholds():
    assert all(is_prime(q) for q in (SMALL, RAW, 8209, 191))
    assert all((1 + 58*y*y) % p for p in range(2, 31) if is_prime(p) for y in range(p))
    assert 31**21 > 2**104 and 104*(RAW//21) > BITS
    assert SMALL > max(BITS//25, LIVE) and RAW > SIZE
    assert pow(3, (SMALL-1)//2, SMALL) == SMALL-1
    lower = max(BITS//25, 13_876_596 * 24//25 + 30_000)
    for weight in range(1, 5):
        eligible = [1 + sum(1 << j for j in indices)
                    for indices in combinations(range(1, 24), weight-1)]
        primes = [q for q in eligible if q > lower and is_prime(q)]
        if primes:
            assert weight == 4 and primes == [SMALL]
            break
    else:
        raise AssertionError("Missing field")
    assert 29*(3073 + 6*(SIZE-1))**2 < 2**63
    assert 4*8208 + 1 == 32833 and 32833**4 < 2**61
    assert 6*190 + 1 == 1141 and 1141**6 < 2**61
    assert 7**8 < SMALL and 9**8 > LIVE
    assert BITS//25 == 13_287_714
    print("Multiplicity, spare tags, field square bits", BITS//25,
          SMALL-1-LIVE, (SMALL**2).bit_length())


def convolve(left, right, modulus):
    limit = len(left)-1
    out = [0]*(limit+1)
    for d in range(1, limit+1):
        for k in range(1, limit//d+1):
            out[d*k] += left[d]*right[k]
    return [value % modulus for value in out]


def ordered(q, limit):
    base = [0] + [1]*limit
    current = base
    products = 0
    for bit in bin(q)[3:]:
        current = convolve(current, current, q*q)
        products += 1
        if bit == "1":
            current = convolve(current, base, q*q)
            products += 1
    return current, products


def direct_checks():
    limit = 2048
    prime_power = {}
    for p in range(2, limit+1):
        if is_prime(p):
            n = p
            e = 1
            while n <= limit:
                prime_power[n] = e
                n *= p
                e += 1
    for q in (SMALL, RAW):
        start = process_time()
        table, products = ordered(q, limit)
        elapsed = process_time() - start
        for n in range(2, limit+1):
            expected = q*pow(prime_power[n], -1, q) if n in prime_power else 0
            assert table[n] == expected
        print("Field, products, direct coefficients, CPU", q, products, limit-1, elapsed)
    # Multiplicity q can leave a nonzero divided result on a mixed integer.
    table, _ = ordered(5, 3*2**5)
    assert table[3*2**5] == 5
    print("Over-limit mixed example", 3*2**5, table[3*2**5])


def recover(total, prime, capacity):
    """Power sums encode a multiset. Pad by zeros before applying Newton."""
    base = capacity*(prime-1)+1
    powers = [0]
    for _ in range(capacity):
        total, digit = divmod(total, base)
        powers.append(digit % prime)
    assert total == 0
    return newton(powers, prime)


def newton(powers, prime):
    capacity = len(powers)-1
    coefficients = [1]
    for j in range(1, capacity+1):
        value = sum(coefficients[j-k]*powers[k] for k in range(1, j+1))
        coefficients.append(-value*pow(j, -1, prime) % prime)
    roots = fmpz_mod_poly_ctx(prime)(coefficients[::-1]).roots()
    assert sum(m for _, m in roots) == capacity
    return sorted(int(x) for x, m in roots for _ in range(m) if x)


def paired(rows, p):
    """Read out all six powers in three calls on the same unknown support."""
    base = 2**29
    assert 6*(RAW-1) < base and base**2 < p
    powers = [0]
    for j in (1, 3, 5):
        total = sum((pow(i+1, j, RAW) + base*pow(i+1, j+1, RAW))*hit
                    for i, hit in rows) % p
        powers.extend((total % base % RAW, total // base % RAW))
    return [x-1 for x in newton(powers, RAW)]


def pack(x, prime, capacity):
    base = capacity*(prime-1)+1
    return sum(pow(x, k+1, prime)*base**k for k in range(capacity))


def periodic(rows, p, prime, capacity):
    period = prime-1
    selected = 0
    step = 1
    calls = 0
    while step < SIZE:
        total = sum(pack(i % period + 1, prime, capacity)*hit for i, hit in rows) % p
        calls += 1
        digits = recover(total, prime, capacity)
        assert digits == sorted(i % period + 1 for i, hit in rows if hit)
        if not digits:
            return None, calls
        choice = digits[0]-1
        rows = [(i//period, hit) for i, hit in rows if i % period == choice]
        selected += step*choice
        step *= period
    return selected, calls


def bisect(rows):
    while len(rows) > 1:
        middle = len(rows)//2
        rows = rows[:middle] if sum(hit for _, hit in rows[:middle]) else rows[middle:]
    return rows[0][0] if rows else None


def codebook(q, branches, capacity, bases=range(7, 128)):
    """A lookup for nonempty children with zero reserved for the default branch."""
    expected = comb(branches-1+capacity, capacity)
    for a in bases:
        weights = [0] + [pow(a, j, q) for j in range(branches-1)]
        table = {}
        for digits in combinations_with_replacement(range(branches), capacity):
            code = sum(weights[d] for d in digits) % q
            if code in table:
                break
            table[code] = next((d for d in digits if d), 0)
        if len(table) == expected:
            # Independently extend by one nonzero digit, in nonincreasing order.
            seen = {0}
            def check(residue, maximum, depth):
                if depth == capacity:
                    return
                for d in range(1, maximum+1):
                    value = (residue + a**(d-1)) % q
                    assert value not in seen and table[value] == d
                    seen.add(value)
                    check(value, d, depth+1)
            check(0, branches-1, 0)
            assert len(seen) == expected
            print("Code q, branches, capacity, base, entries", q, branches, capacity, a, expected)
            return weights, table
    print("No code in range", q, branches, capacity)
    return None


def project(hits, size, weights, q, table=None):
    """Simulate the exact projected coefficient on supplied hit positions."""
    b = len(weights)
    selected = 0
    step = 1
    terms = calls = 0
    while size > 1:
        residue = sum(weights[i % b] for i in hits) % q
        if table is None:
            child = 0
            for j in range(1, b):
                if residue % 7:
                    child = j
                    break
                residue //= 7
        else:
            child = table[residue]
        terms += size - (size+b-1)//b
        calls += 1
        hits = [i//b for i in hits if i % b == child]
        size = (size+b-1-child)//b
        selected += step*child
        step *= b
    return selected, terms, calls


def adaptive_checks():
    cases = [(9, 6, SMALL, [0]+[7**j for j in range(8)], None)]
    for b, h, q in [(11, 6, SMALL), (16, 4, SMALL), (16, 6, RAW), (16, 6, SMALL)]:
        code = codebook(q, b, h)
        if code:
            cases.append((b, h, q, *code))
    p = fields()[0]
    reduced = reduced_rows()
    rows = [(i, 1-pow(d, p-1, p)) for i, _, d in reduced]
    assert all(hit == (d == 0) for (_, hit), (_, _, d) in zip(rows, reduced))
    tested = overfull = binary = 0
    calls = [0, 0]
    for size in range(1, len(rows)+1):
        for subset in combinations(rows, size):
            hits = [i for i, hit in subset if hit]
            assert paired(subset, p) == sorted(hits)
            if hits:
                assert bisect(subset) in hits
                binary += 1
            for j, (prime, h) in enumerate(((8209, 4), (191, 6))):
                if len(hits) > h:
                    overfull += 1
                    continue
                picked, cost = periodic(subset, p, prime, h)
                assert picked in hits if hits else picked is None
                calls[j] = max(calls[j], cost)
            for b, h, q, weights, table in cases:
                if len(hits) <= h:
                    picked, terms, _ = project(hits, SIZE, weights, q, table)
                    assert not hits or picked in hits
                    assert terms < SIZE
            tested += 1
    assert (tested, overfull, binary) == (255, 8, 248)
    six = [0, 1, 2, 3, LIVE-1, SIZE-1]
    assert paired([(i, 1) for i in six], p) == six
    assert paired([(7, 1-pow(2*p, p-1, p))], p) == [7]
    assert comb(LIVE, 6) > 2**128
    print("Six-set information bits", log2(comb(LIVE, 6)))
    print("Subsets, overfull four, binary successes on nonempty answers, calls",
          tested, overfull, binary, calls)
    for prime, h in [(8209, 4), (191, 6)]:
        period = prime-1
        for indices in ([0], [SIZE-1], [0, SIZE-1], [period*j for j in range(h)],
                        [SIZE-1-period*j for j in range(h)]):
            picked, _ = periodic([(i, 1) for i in indices], p, prime, h)
            assert picked in indices
    for b, h, q, weights, table in cases:
        maximum = 0
        for indices in ([0], [LIVE-1], [0, LIVE-1], [b*j for j in range(h)],
                        [LIVE-1-b*j for j in range(h)]):
            picked, terms, depth = project(indices, LIVE, weights, q, table)
            assert picked in indices and terms <= LIVE-1
            maximum = max(maximum, depth)
        assert b**(maximum-1) < LIVE <= b**maximum
        print("Rank plan, worst depth, terms on rank zero", b, maximum,
              project([0], LIVE, weights, q, table)[1])


def price():
    lower = Fraction(869, 1500)
    six = Fraction(47, 80)
    risk = Fraction(LIVE*(BITS//61), 2**57) + Fraction(1, 2**128)
    for period, chance in [(8208, lower), (190, six)]:
        size = SIZE
        terms = LIVE
        while size > period:
            size = (size+period-1)//period
            terms += size
        print("Period, term cap, seconds/term, conditional lower",
              period, terms, 26_935_000/terms, float(chance-risk))
    print("One-field risk, seconds/term, exact lower", float(risk),
          26_935_000/(LIVE-1), float(six))
    # Measured cost of this band extrapolated to successive doubled ranges.
    allowance = 31_536_000
    extra = int(log2(1+allowance/0.439497))
    assert 0.439497*(2**extra-1) <= allowance < 0.439497*(2**(extra+1)-1)
    print("Projected cutoff, density multiplier, direct T4-years",
          24+extra, (24+extra)/25, 376_890.98494*25/(24+extra))


if __name__ == "__main__":
    ctx.threads = 1
    thresholds()
    direct_checks()
    adaptive_checks()
    price()
