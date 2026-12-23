"""Exact small coefficient census, positive quartic orbits and row transforms."""

from collections import Counter
from itertools import product
from math import comb, gcd, isqrt, prod

import numpy as np
from flint import fmpz

from prime_cache_rank import binary_rank
from prime_norm_saturated import convolution as direct_convolution
from structure import primes_through


LIMIT = 65535


def convolution(first, second):
    """Sum both orders together, counting each diagonal once."""
    limit = len(first)-1
    out = np.zeros(limit+1, dtype=np.int64)
    for d in range(1, isqrt(limit)+1):
        end = limit//d+1
        out[d*d::d] += first[d]*second[d:end]
        out[d*d+d::d] += second[d]*first[d+1:end]
    return out


def characters(limit):
    indices = np.arange(limit+1)
    minus_three = np.array([0, 1, -1])[indices % 3]
    eight = np.array([0, 1, 0, -1, 0, -1, 0, 1])[indices % 8]
    return minus_three, minus_three*eight, eight


def series(limit):
    first, second, eight = characters(limit)
    ones = np.ones(limit+1, dtype=np.int64)
    ones[0] = 0
    a = convolution(ones, first)
    b = convolution(ones, second)
    divisors = convolution(ones, ones)
    four = convolution(divisors, divisors)
    ideal = convolution(a, convolution(second, eight))
    return a, b, divisors, four, ideal


def binary_points(a, b):
    out = np.zeros(LIMIT+1, dtype=np.int64)
    for x in range(1, isqrt(LIMIT//a)+1):
        for y in range(1, isqrt((LIMIT-a*x*x)//b)+1):
            out[a*x*x+b*y*y] += 1
    return out


def positive(real, radical):
    """Test real + radical*sqrt(2) > 0 using only integer arithmetic."""
    return np.where(real >= 0, (radical > 0) | (real*real > 2*radical*radical),
                    (radical > 0) & (real*real < 2*radical*radical))


def quartic():
    ceiling = isqrt(2*LIMIT)
    outer = isqrt(2*ceiling)
    inner = isqrt(ceiling)
    b, d = np.indices((2*inner+1, 2*inner+1)).reshape(2, -1)-inner
    twice = 2*(b*b-b*d+d*d)
    b, d, twice = (values[twice <= ceiling] for values in (b, d, twice))
    tables = np.zeros((4, LIMIT+1), dtype=np.int64)
    scanned = passed = 0
    for a in range(-outer, outer+1):
        for c in range(-outer, outer+1):
            base = a*a-a*c+c*c
            if base > ceiling:
                continue
            scanned += len(b)
            A = base+twice
            B = (2*a-c)*b+(2*c-a)*d
            norm = A*A-2*B*B
            valid = (A <= ceiling) & (0 < 2*B) & (2*B < A) & (norm <= LIMIT)
            valid &= norm % 24 == 7
            if not valid.any():
                continue
            passed += valid.sum()
            linear = (0 <= 2*c <= a) & ((c != 0) | (d > 0)) & ((2*c != a) | (b > 2*d))
            angular = positive(c, d) & positive(a-2*c, b-2*d)
            strict = 0 < 2*c < a
            for table, mask in zip(tables, (linear, angular, strict, True)):
                np.add.at(table, norm[valid & mask], 1)
    assert np.array_equal(tables[0], tables[1])
    assert np.array_equal(12*tables[0], tables[3])
    print("quartic candidates, first cone, deleted edge errors",
          scanned, int(passed), np.count_nonzero(tables[0] != tables[2]))
    assert np.any(tables[0] != tables[2])
    return tables[0]


def local_cases():
    count = 0
    for alpha, beta in product((-1, 1), repeat=2):
        left = right = 0
        values = []
        for e in range(65):
            left += alpha**e
            right += beta**e
            split = comb(e+3, 3)
            value = split if alpha == beta == 1 else (0 if e & 1 else e//2+1)
            values.append(value)
            correction = alpha*beta*values[e-2] if e >= 2 else 0
            assert value-correction == left*right
            if e % 2 == 0:
                assert (value-split) % 8 == 0
                assert value % 2 == (e % 4 == 0)
            else:
                assert value % 4 == split % 4 == 0
                assert split//4 % 2 == (e % 8 in (1, 3))
            count += 1
    grids = 0
    for exponents in product(range(9), repeat=4):
        # Representatives of all sign types, with the first completely split.
        n = 31**exponents[0]*5**exponents[1]*13**exponents[2]*17**exponents[3]
        if n % 24 != 7:
            continue
        full = prod(comb(e+3, 3) for e in exponents)
        twisted = comb(exponents[0]+3, 3)
        for e in exponents[1:]:
            twisted *= 0 if e & 1 else e//2+1
        assert (full-twisted) % 16 == 0
        odd = [e for e in exponents if e % 2]
        mark = len(odd) == 1 and odd[0] % 8 in (1, 3)
        mark &= all(e % 4 == 0 for e in exponents if e % 2 == 0)
        assert twisted//4 % 2 == mark
        grids += 1
    print("prime-power checks and supported residue profiles", count, grids)


def census():
    a, b, divisors, four, ideal = series(LIMIT)
    ordinary = binary_points(4, 3)
    extra = binary_points(1, 6)
    orbit = quartic()
    first, second, eight = characters(LIMIT)
    for f in (first, second, eight):
        assert np.array_equal(convolution(f, first)[:257],
                              direct_convolution(f[:257].tolist(), first[:257].tolist()))
    mu = np.ones(isqrt(LIMIT)+1, dtype=np.int64)
    for p in primes_through(isqrt(LIMIT)):
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
    corrected = ideal.copy()
    for d in range(2, len(mu)):
        corrected[d*d::d*d] += mu[d]*eight[d]*ideal[1:LIMIT//(d*d)+1]
    prime_times_square = np.zeros(LIMIT+1, dtype=bool)
    for p in primes_through(LIMIT):
        for f in range(1, isqrt(LIMIT//p)+1):
            prime_times_square[p*f*f] = True
    for step, start in ((24, 7), (96, 31)):
        idx = np.arange(start, LIMIT+1, step)
        primes = np.array([bool(fmpz(int(n)).is_prime()) for n in idx])
        pair = ordinary[idx]*extra[idx]
        h = ideal[idx]
        assert np.array_equal(2*ordinary[idx], a[idx])
        assert np.array_equal(2*extra[idx], b[idx])
        assert np.array_equal(4*pair, corrected[idx])
        assert np.array_equal(4*orbit[idx], h)
        assert np.all((h > 0) == (pair > 0))
        assert np.array_equal(h == 4, primes)
        assert np.all((four[idx]-h) % 16 == 0)
        assert np.all((h % 16 == 0) | prime_times_square[idx])
        assert np.all((divisors[idx] % 2) == 0)
        print("census", step, "size, primes, changed, old false singletons, nonprime residues, odd",
              len(idx), primes.sum(), np.count_nonzero(h != 4*pair),
              np.count_nonzero((pair == 1) & ~primes),
              np.count_nonzero((h % 16 != 0) & ~primes),
              np.count_nonzero((h % 8 != 0) & ~primes))
    assert ideal[319] == 0 and four[319] == 16
    assert ideal[31**3] == 20 and ideal[31*5**4] == 12
    assert extra[5] == 0 and b[5] == 2
    assert a[3] != 2*ordinary[3]
    assert np.any((corrected != ideal) & (np.arange(LIMIT+1) % 96 == 31))


def row_split():
    rows = []
    for length, mult in zip((3, 7, 15), (5, 35, 385)):
        step = 96*mult
        origins = [n for n in range(31, step, 96) if gcd(n, step) == 1]
        rows.extend((length, step, n) for n in origins[:8])
    limit = max(n+(size-1)*step for size, step, n in rows)
    a, _, divisors, four, ideal = series(limit)
    _, second, _ = characters(limit)
    totals = Counter()
    for length, step, origin in rows:
        top = isqrt(origin+(length-1)*step)
        wheel_complete = all(step % p == 0 for p in primes_through(length))
        totals["raw"] += length*top
        findings = np.zeros((2, length), dtype=np.int64)
        for d in range(1, top+1):
            if gcd(step, d) != 1:
                continue
            hits = 0
            first = -origin*pow(step, -1, d) % d
            for i in range(first, length, d):
                n = origin+i*step
                if d*d >= n:
                    continue
                other = n//d
                hits += 1
                findings[0, i] += 2*divisors[d]*divisors[other]
                findings[1, i] += 2*second[d]*a[d]*a[other]
            totals["eligible"] += 1
            totals["empty"] += hits == 0
            totals["shared nontrivial"] += d > 1 and hits >= 2
            totals["active terms"] += hits
            if d > 1 and wheel_complete:
                assert hits <= 1
        idx = origin+step*np.arange(length)
        assert np.array_equal(findings[0], four[idx])
        assert np.array_equal(findings[1], ideal[idx])
        totals["labels"] += length
    assert all((415+i*96*5) % 5 == 0 for i in range(3))
    print("row panel, limit", len(rows), limit, dict(totals))


def hankel(bits, size):
    word = sum(int(x) << i for i, x in enumerate(bits[:2*size]))
    mask = (1 << size)-1
    return binary_rank((word >> i) & mask for i in range(size))


def recurrence():
    first, second, eight = characters(47)
    chi = convolution(first, convolution(second, eight))
    ones = np.ones(48, dtype=np.int64)
    tri = convolution(ones, convolution(ones, ones))
    # Truncate on units of six. A length-D divisor mask need not be a prime period.
    assert np.all((chi[1::2]-tri[1::2])[np.arange(1, 48, 2) % 3 != 0] % 2 == 0)
    for cutoff in (11, 17, 31, 47):
        count = sum(range(1, cutoff+1))
        x = np.arange(2*count)
        band = [p for p in primes_through(cutoff) if p > cutoff//2 and p >= 5]
        ranks = []
        for weights in ((1,), (1, 1, 1), (1, -1, 0, 0), (2, 2)):
            values = np.zeros_like(x)
            expected = 0
            for d in range(1, cutoff+1):
                if d % 2 == 0 or d % 3 == 0:
                    continue
                term = sum(w*((31+96*x+96*i) % d == 0) for i, w in enumerate(weights))
                values += chi[d]*term
                if d in band and any(w % 2 for w in weights):
                    # These polynomials have roots only of orders one or three.
                    expected += d-1
            rank = hankel(values % 2, count)
            assert rank >= expected
            if weights[0] == 2:
                assert rank == 0
            ranks.append(rank)
        assert hankel(np.ones_like(x), count) == 1
        assert hankel(np.zeros_like(x), count) == 0
        # With slot step zero the two signed coefficients cancel identically.
        duplicate = sum(w*((31+96*x) % cutoff == 0) for w in (1, -1))
        assert hankel(duplicate % 2, count) == 0
        print("truncation, large-prime frequencies, observed ranks",
              cutoff, sum(p-1 for p in band), ranks)
    bits = 57_047_000
    assert 2*bits+1 < 114_094_290
    assert 6*(bits-1) > 332_192_840
    assert 0.36/(bits*.694) > 2**-27
    assert 1-1.25506/2*bits/(bits-1) > .36


if __name__ == "__main__":
    local_cases()
    census()
    row_split()
    recurrence()
