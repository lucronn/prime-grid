"""A real quartic ideal derivative, one-class sums and universal table limits."""

from bisect import bisect_right
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz, nmod_poly

from pell import floor_sum
from quadratic_line_start import K_BITS, data
from quadratic_line_stride import sample
from structure import primes_through


def weight(a, b):
    return ((a-1)//2+(a*b % 4)//2) % 2


def character_checks():
    residues = list(product(range(1, 8, 2), range(8)))
    for a, b in residues:
        assert weight(a, b) == weight(3*a+4*b, 2*a+3*b)
        for c, d in residues:
            assert weight(a*c+2*b*d, a*d+b*c) == weight(a, b) ^ weight(c, d)
    print("Character products, unit checks", len(residues)**2, len(residues))


def reciprocal(columns, limit):
    # Each factor ranges over all nonnegative valuations, independently.
    series = [1]+[0]*limit
    for j in range(columns):
        step = 2**j
        for e in range(step, limit+1):
            series[e] ^= series[e-step]
    return series


def formal():
    full = reciprocal(3, 7)
    short = reciprocal(2, 7)
    assert full == [1, 1]+[0]*6
    checks = ties = missed = false = 0
    for exps in product(range(8), repeat=3):
        support = sum(x != 0 for x in exps)
        divisors = list(product(*(range(x+1) for x in exps)))
        units = [d for d in divisors if all(v in (0, e) for v, e in zip(d, exps))]
        assert len(units) == 2**support
        for signs in product(range(2), repeat=3):
            if sum(a*b for a, b in zip(exps, signs)) % 2 == 0:
                continue
            target = int(support == 1)
            counts = [0, 0]
            for d in divisors:
                if sum(a*b for a, b in zip(d, signs)) % 2:
                    continue
                for index, series in enumerate((full, short)):
                    counts[index] ^= prod(series[v] for v in d)
            assert counts[0] == target
            missed += counts[1] < target
            false += counts[1] > target
            # Give all three prime ideals the same norm for ties.
            smaller = tie = 0
            for d in units:
                if 2*sum(d) < sum(exps):
                    smaller += 1
                elif 2*sum(d) == sum(exps):
                    tie += 1
                    smaller += sum(a*b for a, b in zip(d, signs)) % 2 == 0
            assert 2*smaller == len(units) and smaller % 2 == target
            ties += bool(tie)
            checks += 1
    assert min(missed, false, ties) > 0
    planted = 17**2*31
    divisors = [d for d in range(1, isqrt(planted)+1) if planted % d == 0]
    coprime = [d for d in divisors if gcd(d, planted//d) == 1]
    assert len(divisors) == 3 and len(coprime) == 2
    print("Frobenius cases, ties, short misses, false hits", checks, ties, missed, false)


def polynomial(x):
    return x**4-4*x*x+2


def root_table(limit):
    """Build every cyclic ideal, via local simple roots and CRT products."""
    local = []
    for p in primes_through(limit):
        if p % 16 not in (1, 15):
            continue
        roots = [int(x) for x, _ in nmod_poly([2, 0, -4, 0, 1], p).roots()]
        assert len(roots) == 4
        local.append((p, roots))

    def visit(q, root, start):
        yield q, root
        for j in range(start, len(local)):
            p, roots = local[j]
            if q*p > limit:
                break
            modulus = p
            while q*modulus <= limit:
                inv = pow(q, -1, modulus)
                for x in roots:
                    combined = root+q*((x-root)*inv % modulus)
                    yield from visit(q*modulus, combined, j+1)
                if q*modulus*p > limit:
                    break
                roots = [x+modulus*(-(polynomial(x)//modulus)*pow(4*x**3-8*x, -1, p) % p)
                         for x in roots]
                modulus *= p

    return list(visit(1, 0, 0))


def interval_count(period, start, stride, length, q, index, lo, hi):
    """Count raw index i = index mod q in [lo,hi) at progression ranks < length."""
    first = lo+(index-lo) % q
    if first >= hi:
        return 0
    n = 1+(hi-1-first)//q
    inv = pow(stride, -1, period)
    offset = (first-start)*inv
    slope = q*inv
    return floor_sum(n, period, slope, offset)-floor_sum(n, period, slope, offset-length)


def floor_checks():
    period = 32
    count = 0
    for start, step in product(range(period), range(1, period, 2)):
        order = sample(period, start, step, period)
        for q, lo, hi in ((1, 0, 32), (3, 7, 32), (7, 5, 29), (37, 0, 16)):
            index = (step+start) % q
            expected = 0
            for length in range(period+1):
                assert interval_count(period, start, step, length, q, index, lo, hi) == expected
                if length < period:
                    i = order[length]
                    expected += lo <= i < hi and i % q == index
                count += 1
    print("Rotation prefixes", count)


def runs(flags):
    first = None
    for i, flag in enumerate(flags+[False]):
        if flag and first is None:
            first = i
        if not flag and first is not None:
            yield first, i
            first = None


def unitary_rows(q, index, quotient, derivative):
    """Expand the linear coprimality condition into signed progressions in z."""
    rows = [(1, 0, 1)]
    for prime, _ in fmpz(q).factor():
        p = int(prime)
        if derivative % p == 0:
            if quotient % p == 0:
                return []
            continue
        bad = -quotient*pow(derivative, -1, p) % p
        corrections = []
        for step, offset, sign in rows:
            residue = offset+step*((bad-offset)*pow(step, -1, p) % p)
            corrections.append((step*p, residue, -sign))
        rows.extend(corrections)
    return [(q*step, index+q*offset, sign) for step, offset, sign in rows]


def linear_checks():
    count = 0
    for q in (1, 3, 9, 15, 45, 77):
        for quotient, derivative in product(range(8), repeat=2):
            index = 2 % q
            rows = unitary_rows(q, index, quotient, derivative)
            for z in range(2*q):
                i = index+q*z
                got = sum(s for step, residue, s in rows if i % step == residue)
                assert got == (gcd(q, quotient+derivative*z) == 1)
                count += 1
    print("Linear gcd checks", count)


def incidences(bits, sign, table, stats):
    k = 1 << bits
    j = bits-2
    x = 1 << (bits-j)
    first_m = (1 << (j-3))+1
    period = 1 << (j-4)
    a, den, radius = data(k)
    initial = sign-k-first_m*x
    wheel = prod(primes_through(31)[1:])

    def candidate(i):
        c = initial-2*x*i
        d = radius-c*c
        return a*a-2*d*d, -16*x*c*d

    values = [candidate(i)[0] for i in range(period)]
    assert values == sorted(values)
    valid = [gcd(a, n) == gcd(den, initial-2*x*i) == 1 for i, n in enumerate(values)]
    actual = [[] for _ in values]
    rows = []
    for q, root in table:
        assert polynomial(root) % q == 0
        index = (k*root+pow(root, -1, q)+initial)*pow(2*x, -1, q) % q
        lo = bisect_right(values, q*q)
        if lo+(index-lo) % q >= period:
            stats["no raw hit"] += 1
            continue
        n0, deriv = candidate(index)
        assert n0 % q == 0
        for modulus, residue, coefficient in unitary_rows(q, index, n0//q, deriv):
            rows.append((modulus, residue, lo, coefficient))
        for i in range(lo+(index-lo) % q, period, q):
            n = values[i]
            assert n % q == 0
            unitary = gcd(q, n0//q+(i-index)//q*deriv) == 1
            assert unitary == (gcd(q, n//q) == 1)
            stats["row hits"] += 1
            if valid[i] and unitary:
                actual[i].append(q)
    labels = []
    for i, n in enumerate(values):
        powers = [int(p)**int(e) for p, e in fmpz(n).factor()]
        label = int(fmpz(n).is_prime())
        assert valid[i] or not label
        if valid[i]:
            expected = [prod(v) for v in product(*((1, z) for z in powers)) if prod(v)**2 < n]
            assert sorted(actual[i]) == sorted(expected)
            if len(expected) % 2 != label:
                assert len(powers) == 1 and not label
                stats["higher powers"] += 1
        labels.append(label)
    stats["raw"] += period
    stats["valid"] += sum(valid)
    stats["primes"] += sum(labels)
    for cutoff in (1, wheel):
        accepted = [ok and gcd(n, cutoff) == 1 for n, ok in zip(values, valid)]
        for start, step in product(range(period), range(1, period, 2)):
            order = sample(period, start, step, period)
            for length in range(period+1):
                total = 0
                for q, index, lo, coefficient in rows:
                    for left, right in runs(accepted):
                        total += coefficient*interval_count(
                            period, start, step, length, q, index, max(left, lo), right)
                expected = sum(len(actual[i]) for i in order[:length] if accepted[i])
                assert total == expected
                stats["prefixes"] += 1
                stats["parity differences"] += total % 2 != sum(labels[i] for i in order[:length]) % 2


def miniature():
    stats = Counter()
    for bits in (7, 8):
        start = process_time()
        limit = 2 << (2*bits)
        table = root_table(limit)
        elapsed = process_time()-start
        assert len(table) == len(set(table))
        for sign in (-1, 1):
            incidences(bits, sign, table, stats)
        print("Bits, rows, setup CPU, total CPU", bits, len(table), elapsed, process_time()-start)
    assert stats["parity differences"] == 0
    print("Small ideals", dict(stats))


def boxes():
    for h in (8, 16, 32, 64):
        seen = set()
        for a, b in product(range(5*h+1, 6*h, 2), range(1, h)):
            if gcd(a, b) > 1:
                continue
            q = a**4-4*a*a*b*b+2*b**4
            root = -a*pow(b, -1, q) % q
            assert q > 2*h*h and polynomial(root) % q == 0
            assert (q, root) not in seen
            seen.add((q, root))
        print("Box width, distinct cyclic rows", h, len(seen))


def ideal_counts():
    limit = 4096
    coeff = (1, 1j, -1j, -1, -1, -1j, 1j, 1)
    series = [0]*(limit+1)
    series[1] = 1
    for power in range(4):
        nxt = [0]*(limit+1)
        for n in range(1, limit+1, 2):
            c = coeff[(n % 16)//2]**power
            for m in range(1, limit//n+1, 2):
                nxt[n*m] += series[m]*c
        series = nxt
    euler = [0]*(limit+1)
    euler[1] = 1
    for p in primes_through(limit)[1:]:
        degree = 1 if p % 16 in (1, 15) else 2 if p % 16 in (7, 9) else 4
        step = p**degree
        for _ in range(4//degree):
            for i in range(step, limit+1, step):
                euler[i] += euler[i//step]
    assert series == euler
    print("Convolution coefficients, ideals", limit, sum(euler))
    # Lower bounds from a finite character sum with the elementary tail 16/M.
    sums = [sum(Q(int((coeff[(n % 16)//2]**power).real), n)
                for n in range(1, limit+1, 2)) for power in (1, 2)]
    low = (sums[0]-Q(16, limit))**2*(sums[1]-Q(16, limit))/2
    assert min(sums) > Q(16, limit) and low > Q(1, 8)
    assert 2**27*4 > 4*K_BITS+2 and 2**24*26 > 4*K_BITS+2
    assert Q(3**64, factorial(64)) < Q(1, 2**160)
    assert Q(17, 16)*Q("2.622") < 3
    # 2^26-wheel, all principal-coordinate exceptions, and square tail.
    assert Q("2.005")+Q(3, 8)+4*(Q("0.0601")+Q("0.00003714")) < Q("2.622")
    assert Q(20, 2**26) < Q(1, 1024)
    bits = 2*K_BITS-9
    max_units = (4*K_BITS+2)//26
    print("Leading constant above, table bits, unitary exponent, incidence gap bits",
          float(low), bits, max_units, bits-max_units-26)


def class_fifteen(bits):
    """Count primes in the top octave in class 15 modulo 16."""
    lo = 1 << (bits-1)
    flags = np.ones(lo//16, dtype=bool)
    for p in primes_through(isqrt(2*lo))[1:]:
        flags[(-(lo+15)*pow(16, -1, p)) % p::p] = False
    return lo+15+16*np.flatnonzero(flags)


def screened_rows():
    small = [p for p in primes_through(2**15) if p > 2**14 and p % 16 == 15]
    assert list(class_fifteen(15)) == small
    primes = class_fifteen(27)
    census = len(primes)
    k = np.ones_like(primes)
    for digit in bin(K_BITS)[2:]:
        k = k*k*(1+int(digit)) % primes
    assert np.all((2*k*k-1) % primes)
    assert np.all((2*(k+1)**2-1) % primes)
    assert 4**5*comb(census, 5) > 2**97
    available = census-2_750_535//26
    rows = 4**5*comb(available, 5)
    assert rows > 2**95
    classes = 3_957_718
    extra = 2*3_610_184+6_643_856+5
    e4 = sum(comb(classes, i) for i in range(5))
    e5 = e4+comb(classes, 5)
    mass = Q("2.005")
    low = Q("0.12651")-mass**6/factorial(6)
    high = Q("0.12654")+mass**5/factorial(5)
    loss = 2*Q("0.00003714")+Q("0.0601")+Q(5, 2**26)
    survival = low-high*loss-Q(e5+extra*(1+e4), 2**117)
    assert survival > Q(1, 100)
    print("Small and full class, usable, rows, bit length, survivor floor",
          len(small), census, available, rows, rows.bit_length(), float(survival))


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    character_checks()
    formal()
    floor_checks()
    linear_checks()
    miniature()
    boxes()
    ideal_counts()
    screened_rows()
    print("CPU excluding imports", process_time()-begin)
