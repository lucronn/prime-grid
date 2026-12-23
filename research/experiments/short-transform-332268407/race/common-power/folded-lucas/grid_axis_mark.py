"""Read the number of packed primes from a second-degree determinant coefficient."""
from itertools import combinations
from math import isqrt, prod
from statistics import median
from time import process_time, process_time_ns

from flint import ctx, fmpz, nmod_mat, nmod_poly
from gmpy2 import gcd, lcm, mpz, powmod

from grid_axis_packed import CUTOFF, DEPTH, OFF, choices, multiplier, wheel
from grid_axis_reciprocal import LABEL_LOG_FLOOR
from grid_axis_window import records
from grid_strip_holdout import small_primes

MOD = 2**24 - 3
K = 114_371_854


def allowed(n, q):
    """Small exact version of the exclusion on proper divisors."""
    return all(n % d or (d % q != 1 and (n//d) % q != 1)
               for d in range(2, isqrt(n)+1))


def marked_entry(n, q):
    """Read 2 times the inverse entry along the orbit, stopping at either sign."""
    a = pow(3, q//2, n)
    step = a*a % n
    current = a
    for i in range(n):
        if current == 1:
            return 0, i+1
        if current == n-1:
            return (-1)**i, i+1
        current = current*step % n
    raise AssertionError("Orbit did not reach either sign")


def controls():
    pairs = []
    for k in range(4, 18, 2):
        q = 1 << k
        for tag in range(1, isqrt(80_000//q)+1, 2):
            n = 1 + q*tag**2
            if tag % 3 and allowed(n, q):
                pairs.append((n, q))
    return pairs


def determinant_product(batch, weights):
    """Build the actual uncompressed disjoint permutation and interpolate at d+1 points."""
    size = sum(n-1 for n, _ in batch)
    matrix = nmod_mat(size, size, MOD)
    marks = []
    offset = 0
    for (n, q), w in zip(batch, weights, strict=True):
        a = pow(3, q//2, n)
        for j in range(1, n):
            column = offset+j-1
            row = offset+(a*a*j % n)-1
            matrix[column, column] = 1
            matrix[row, column] += 1
        marks.append((offset+a-1, offset+n-2, 2*w))
        offset += n-1
    base = int(matrix.det())
    inverse = pow(base, -1, MOD)
    data = []
    for t in range(len(batch)+1):
        changed = nmod_mat(matrix)
        for row, column, w in marks:
            changed[row, column] += t*w
        data.append(int(changed.det()) * inverse % MOD)
    poly = nmod_poly([], MOD)
    for t, value in enumerate(data):
        others = [r for r in range(len(data)) if r != t]
        scale = value * pow(prod(t-r for r in others), -1, MOD) % MOD
        term = nmod_poly([scale], MOD)
        for r in others:
            term *= nmod_poly([-r, 1], MOD)
        poly += term
    reflected = nmod_poly([(-1)**j * int(c) for j, c in enumerate(poly.coeffs())], MOD)
    actual = poly*reflected
    expected = nmod_poly([1], MOD)
    for (n, _), w in zip(batch, weights, strict=True):
        if fmpz(n).is_prime():
            expected *= nmod_poly([1, 0, -w*w], MOD)
    assert actual == expected
    return -int(actual[2]) % MOD


def check_small():
    assert fmpz(MOD).is_prime() and (1 << DEPTH) < MOD
    pairs = controls()
    results = [marked_entry(n, q) for n, q in pairs]
    truth = [int(fmpz(n).is_prime()) for n, _ in pairs]
    assert [entry**2 for entry, _ in results] == truth
    print("Labels, primes, inverse signs and maximum visited positions", len(pairs), sum(truth),
          [sum(entry == sign for entry, _ in results) for sign in (-1, 0, 1)],
          max(hops for _, hops in results))
    for (n, q), (value, hops) in zip(pairs, results, strict=True):
        if n in (17, 65, 257, 401, 785, 40_001):
            print("Label, Q, marked entry, hops", n, q, value, hops)

    # Test literal determinants with both multiple primes and nontrivial cycles.
    dense = [pair for pair in pairs if pair[0] <= 401]
    dense.sort()
    assert [n for n, q in dense] == [17, 65, 257, 401]
    totals = []
    for weights in ([1]*4, [1, 2, 3, 4], [2, 3, 4, 5]):
        totals.append(determinant_product(dense, weights))
    assert totals == [3, 26, 45]
    print("Literal determinant dimension, three second coefficients",
          sum(n-1 for n, q in dense), totals)
    # Work only on the two low coefficients for all subsets of twelve positions.
    sample = [i for i, (v, _) in enumerate(results) if v][:6]
    sample += [i for i, (v, _) in enumerate(results) if not v][:6]
    checked = 0
    for length in range(len(sample)+1):
        for subset in combinations(sample, length):
            linear = quadratic = 0
            for i in subset:
                e = results[i][0]
                quadratic = (quadratic + linear*e) % MOD
                linear = (linear + e) % MOD
            assert (linear**2-2*quadratic) % MOD == sum(truth[i] for i in subset)
            checked += 1
    print("Low-coefficient subset checks", checked)

    loops = 40
    start = process_time_ns()
    for _ in range(loops):
        walk = [marked_entry(n, q)[0]**2 for n, q in pairs]
    elapsed = process_time_ns()-start
    start = process_time_ns()
    for _ in range(loops):
        euler = [int(pow(3, n//2, n) == n-1) for n, _ in pairs]
    reference = process_time_ns()-start
    assert walk == euler == truth
    print("Orbit and individual Euler ms per batch, ratio",
          elapsed/(loops*1e6), reference/(loops*1e6), elapsed/reference)


def first_visit():
    """Exact walk lengths on verified reduced primes, using the known tag factors."""
    weights = choices(4, 5)
    assert weights == [11, 17, 53, 563]
    wheel_primes = [p for p in small_primes(211) if p % 4 == 1]
    factors = sorted(set(wheel_primes + [5, *map(int, weights)]))
    assert all(fmpz(p).is_prime() for p in factors)
    f = prod(wheel_primes)
    tags = [f*int(multiplier(j, 5, weights)) for j in range(16)]
    for first, end in ((80, 129), (129, 257)):
        lengths, lost, signs = [], [], []
        for s in range(first, end):
            for tag in tags:
                h = tag**2
                n = 1 + (h << (2*s))
                if not fmpz(n).is_prime():
                    continue
                a = pow(3, 1 << (2*s-1), n)
                assert pow(a, h, n) == n-1
                d = h
                for p in factors:
                    while d % p == 0 and pow(a, d//p, n) == n-1:
                        d //= p
                assert pow(a, d, n) == n-1
                assert all(pow(a, d//p, n) != n-1 for p in factors if d % p == 0)
                lengths.append(((d+1)//2).bit_length())
                lost.append(h.bit_length()-d.bit_length())
                signs.append((-1)**((d-1)//2))
        print("s range, labels, primes, min/median/max hop bits, full orders, max lost bits, negative",
              first, end-1, (end-first)*len(tags), len(lengths), min(lengths),
              median(lengths), max(lengths), lost.count(0), max(lost), signs.count(-1))


def jump_exponent(f, k, off, weights):
    """Smallest common multiple of (n_j-1)/2 on the full binary grid."""
    shared = prod(lcm(off, on) for on in weights)
    return (f * shared)**2 << (k-1)


def check_jumps():
    batches = hits = 0
    for off in (11, 19, 35, 65, 91):
        weights = choices(4, off)
        tags = [multiplier(j, off, weights) for j in range(16)]
        first = (tags[-1]**2).bit_length()
        first += first % 2
        for k in range(first, first+24, 2):
            labels = [1+(t*t << k) for t in tags]
            assert labels[-1] < 1 << (2*k)
            jump = jump_exponent(1, k, off, weights)
            original = (tags[0]*tags[-1])**2 << (k-1)
            direct = mpz(1)
            for n in labels:
                direct = lcm(direct, n//2)
            assert jump == direct < original
            batch = prod(labels)
            primes = [n for n in labels if fmpz(int(n)).is_prime()]
            for exponent in (jump, original):
                assert gcd(batch, powmod(3, exponent, batch)+1) == prod(primes)
            batches += 1
            hits += len(primes)
    print("Reduced jump batches, labels, prime occurrences", batches, 16*batches, hits)


def price():
    smallest = LABEL_LOG_FLOOR - K
    assert smallest == 217_820_956
    budget = 365*86400*10**18
    assert budget.bit_length() == 85
    # In the odd group of order h, the i-th test has at most 2*i+1 roots.
    # The first B tests therefore cover at most B squared group elements.
    upper_bits = smallest - 2*budget.bit_length()
    assert upper_bits == 217_820_786
    print("Random nonsquare, one-year sequential hit probability below 2^-",
          upper_bits)
    weights = choices(DEPTH, OFF, 48)
    low, high = mpz(OFF)**DEPTH, prod(weights)
    excluded = set(records()[:, 1].tolist())
    assert not excluded.intersection({0, (1 << DEPTH)-1})
    assert [gcd(OFF, on) for on in weights] == [1, 1, 127]+[1]*20
    assert gcd(low, high) == 127
    f = wheel(CUTOFF)
    original = (f*low*high)**2 << (K-1)
    jump = jump_exponent(f, K, OFF, weights)
    assert original == 127**2 * jump
    assert (jump >> (K-1)) == (f*lcm(low, high))**2
    assert (original.bit_length(), jump.bit_length()) == (340_589_467, 340_589_453)
    print("Original bits, minimum common jump bits, saved squarings",
          original.bit_length(), jump.bit_length(), original.bit_length()-jump.bit_length())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    check_small()
    first_visit()
    check_jumps()
    price()
    print("CPU seconds after imports", process_time()-started)
