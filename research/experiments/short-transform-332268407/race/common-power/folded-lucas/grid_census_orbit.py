"""Doubling orbits in the Mersenne shift sum and limits on monomial queries."""
from hashlib import sha256
from itertools import permutations, product
from math import isqrt
from statistics import median
from time import process_time, process_time_ns

import numpy as np
from flint import ctx, fmpz, nmod_mat

from grid_census import extended_labels, range_data, read, verified_tests
from grid_census_gauss import powered_sum
from grid_census_pole import advance, mersenne


def period(p):
    """Order of 2 in the exponent field modulo signs."""
    s = (p-1)//2
    for prime, _ in fmpz(s).factor():
        r = int(prime)
        while s % r == 0 and pow(2, s//r, p) in (1, p-1):
            s //= r
    return s


def cycles(p):
    h = (p-1)//2
    seen = set()
    result = []
    for i in range(1, h+1):
        if i in seen:
            continue
        orbit = []
        j = i
        while j not in seen:
            seen.add(j)
            orbit.append(j)
            j = min(2*j, p-2*j)
        assert j == i
        result.append(orbit)
    assert len(seen) == h
    return result


def aggregate(p, modulus, y1=None):
    """Omit one powered entry per orbit, also using 1+2^3=3^2."""
    h = (p-1)//2
    exponent = (modulus-1)//2
    orbits = cycles(p)
    delta = 1 if pow(2, len(orbits[0]), p) == 1 else -1
    supplied = y1 is not None
    if not supplied:
        y1 = pow(fmpz(3), exponent, modulus)
    values = {1: y1, 3: y1*y1 % modulus}
    for orbit in orbits:
        omitted = next(j for j in orbit if j not in (1, 3))
        partial = fmpz(1)
        for j in orbit:
            if j == omitted:
                continue
            if j not in values:
                values[j] = pow((fmpz(1) << j)+1, exponent, modulus)
            partial = partial*values[j] % modulus
        values[omitted] = delta*pow(partial, -1, modulus) % modulus
    assert len(values) == h
    calls = h-len(orbits)-1-int(supplied)
    return (1+2*sum(values.values())) % modulus, values, calls


def distinct_word(p, orbits):
    """Give each signed coordinate a distinct bit position under all constraints."""
    h = (p-1)//2
    c, s = len(orbits), len(orbits[0])
    if p == 7:
        return {1: 1, 2: 4, 3: 2}
    if c == 1:
        positions = list(range(1, h//2+1))+list(range(-(h//2), 0))
        if h % 2:
            positions.append(0)
        indices = [1, 3]+[j for j in range(1, h+1) if j not in (1, 3)]
        return dict(zip(indices, (x % p for x in positions), strict=True))

    blocks = [[] for _ in orbits]
    used = {1, 2}
    for k, orbit in enumerate(orbits):
        for j, b in ((1, 1), (3, 2)):
            if j in orbit:
                blocks[k].extend((b, -b))
        if s % 2:
            a = k+3
            triple = (a, a+c, -2*a-c)
            blocks[k].extend(triple)
            used.update(map(abs, triple))
    unused = iter(r for r in range(1, h+1) if r not in used)
    result = {}
    for orbit, block in zip(orbits, blocks):
        while len(block) < s:
            r = next(unused)
            block.extend((r, -r))
        for j, b in ((1, 1), (3, 2)):
            if j in orbit:
                result[j] = b
                block.remove(b)
        other = [j for j in orbit if j not in (1, 3)]
        result.update(zip(other, (x % p for x in block), strict=True))
    return result


def dimension_check(p, orbits, gamma):
    """Enumerate maximal matchings on the predicted transcript."""
    h = (p-1)//2
    rows = [[int(i in orbit) for i in range(1, h+1)] for orbit in orbits]
    rows.append([-2, 0, 1]+[0]*(h-3))
    rank = nmod_mat(rows, p).rank()
    assert rank == len(orbits)+1
    positive = [i for i in range(1, h+1) if gamma[i] == 1]
    negative = [i for i in range(1, h+1) if gamma[i] == -1]
    assert len(negative)-len(positive) == h % 2
    best = h
    for order in permutations(negative):
        checks = []
        for j, minus in enumerate(order):
            eq = [0]*h
            eq[minus-1] = 1
            if j < len(positive):
                eq[positive[j]-1] = -1
            checks.append(eq)
        best = min(best, nmod_mat(rows+checks, p).rank()-rank)
    assert best >= (h-len(orbits)+1)//2-1
    if len(orbits) == 1 and p >= 11:
        assert best == (h+1)//2
    print("p, orbits, dimension, exact decision queries on prediction", p, len(orbits), h-rank, best)


def all_lines(p, gamma):
    """Compare signed grouping to direct sums over every direction in one orbit."""
    h, modulus = (p-1)//2, (1 << p)-1
    target = (-1)**h % modulus
    count = passes = 0
    for free in product(range(p), repeat=h-2):
        v = [0, free[0], -sum(free)-2*free[0], 2*free[0], *free[1:]]
        signs = [0]*p
        for j in range(1, h+1):
            signs[v[j] % p] += gamma[j]
        accepted = all((1+2*sum(gamma[j]*(1 << (t*v[j] % p)) for j in range(1, h+1)))
                       % modulus == target for t in range(p))
        assert accepted == (not any(signs[1:]))
        passes += accepted
        count += 1
    print("p, directions, preserve every multiple", p, count, passes)


def controls():
    exponents = [p for p in range(7, 258, 2) if fmpz(p).is_prime()]
    direct = reduced = reused = primes = entries = 0
    for p in exponents:
        modulus = mersenne(p)
        h = (p-1)//2
        exponent = (modulus-1)//2
        reference = powered_sum(p, modulus)
        result, values, calls = aggregate(p, modulus)
        type4 = pow(fmpz(3), exponent+1, modulus)
        alternative, _, fewer = aggregate(p, modulus, type4*pow(fmpz(3), -1, modulus) % modulus)
        assert reference == result == alternative
        assert values[3] == pow(fmpz(3), modulus-1, modulus)
        assert all(values[min(i, p-i)] == pow((fmpz(1) << i)+1, exponent, modulus)
                   for i in range(1, p))
        prime = advance(fmpz(4), p-2, modulus) == 0
        assert (result == (-1)**h % modulus) == prime
        primes += prime
        direct += p
        reduced += calls
        reused += fewer
        entries += p-1
        orbits = cycles(p)
        s = period(p)
        assert all(len(orbit) == s for orbit in orbits)
        gamma = {i: int(((fmpz(1) << i)+1).jacobi(modulus)) for i in range(1, h+1)}
        assert 1+2*sum(gamma.values()) == (-1)**h
        assert gamma[1] == -1 and gamma[3] == 1
        word = distinct_word(p, orbits)
        assert len(set(word.values())) == h and word[3] == 2*word[1]
        for orbit in orbits:
            assert sum(word[i] for i in orbit) % p == 0
            assert np.prod([gamma[i] for i in orbit]) == (1 if pow(2, s, p) == 1 else -1)
        if p <= 23:
            dimension_check(p, orbits, gamma)
        if p <= 13:
            all_lines(p, gamma)
    print("Exponents, primes, composites, shifted terms", len(exponents), primes, len(exponents)-primes, entries)
    print("Reference, reduced, supplied type 4 power counts", direct, reduced, reused)
    return [p for p in exponents if 127 <= p <= 181]


def larger_controls():
    labels = [263, 293, 317, 347, 389, 431, 461, 499, 521, 607]
    entries = 0
    for p in labels:
        modulus = mersenne(p)
        result, values, _ = aggregate(p, modulus)
        prime = advance(fmpz(4), p-2, modulus) == 0
        assert (result == (-1)**(p//2) % modulus) == prime == (p in (521, 607))
        m = int(modulus)
        for d in range(1, (p+1)//2):
            assert values[d] == pow((1 << d)+1, (m-1)//2, m)
            entries += 1
    print("Larger controls, folded values checked against Python", len(labels), entries)
    return labels[-3:]


def timing(labels):
    cases = [(p, mersenne(p)) for p in labels]

    def direct(p, m):
        return powered_sum(p, m) == (-1)**(p//2) % m

    def reduced(p, m):
        return aggregate(p, m)[0] == (-1)**(p//2) % m

    def lucas(p, m):
        return advance(fmpz(4), p-2, m) == 0

    times = {fn: [] for fn in (direct, reduced, lucas)}
    expected = [lucas(*case) for case in cases]
    for order in permutations(times):
        for fn in order:
            start = process_time_ns()
            answers = [fn(*case) for case in cases]
            times[fn].append((process_time_ns()-start)/1e6)
            assert answers == expected
    print("Cases, medians ms for reference, reduced, Lucas", len(cases),
          [median(t) for t in times.values()])


def census():
    labels, bits, more, _ = range_data()
    labels, _ = extended_labels(labels, bits, more)
    assert len(labels) == 2_329_806
    assert sha256(labels.astype("<u4").tobytes()).hexdigest() == (
        "2790562c747e6e7b0054112f1de70ab4cefaf7f29b69e273be6886fa96684f11")
    verified = verified_tests(read("all-prp.csv.gz"))
    parents = [p for (p, kind), word in verified.items()
               if kind == 1 and int(word, 16) > 1 and fmpz(p).is_prime()]
    assert len(parents) == 2091 and not np.intersect1d(parents, labels).size
    print("Verified negative type 1 words, matching open labels", len(parents), 0)
    periods = np.fromiter((period(int(p)) for p in labels), dtype=np.int64, count=len(labels))
    half = (labels-1)//2
    num = half//periods
    assert np.all(half == periods*num) and periods.min() >= 29
    exact = half-num-1
    decision = np.where(num == 1, (half+1)//2, (half-num+1)//2-1)
    print("One orbit, minimum s, maximum c", int((num == 1).sum()), periods.min(), num.max())
    for name, counts in (("Orbit size", periods), ("Exact", exact), ("Decision lower bound", decision)):
        i = counts.argmin()
        print(name, "minimum at p, s, c, count", labels[i], periods[i], num[i], counts[i])
    print("Sum of h, c, reduced counts", half.sum(), num.sum(), exact.sum())
    for p in (332268407, 337223773):
        i = int(labels.searchsorted(p))
        assert labels[i] == p and num[i] == 1
        print("p, s, end sign, exact, decision", p, periods[i], pow(2, int(periods[i]), p), exact[i], decision[i])
    # Redo selected orders with a separate factorization-free test over divisors of h.
    for i in [*range(0, len(labels), 10007), int(periods.argmin()), int(exact.argmin()), int(decision.argmin())]:
        p, h = int(labels[i]), int(half[i])
        divisors = {d for d in range(1, isqrt(h)+1) if h % d == 0}
        divisors.update(h//d for d in list(divisors))
        assert min(d for d in divisors if pow(2, d, p) in (1, p-1)) == periods[i]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    timing(controls())
    timing(larger_controls())
    census()
    print("CPU seconds", process_time()-start)
