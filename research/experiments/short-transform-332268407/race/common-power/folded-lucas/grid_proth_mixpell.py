"""Two small coefficients for mixed Proth and Riesel primality flags."""
from collections import Counter
from fractions import Fraction
from math import isqrt
from statistics import median
from time import process_time

from flint import ctx, fmpz, nmod_poly

from grid_proth_mix import bands, independent, labels
from grid_proth_mixearly import interval_count, mixed_product

MODULUS = 2_147_483_647
TARGETS = {17, 31, 35, 38, 2, 37}


def rescaled(n, positive):
    """Largest 4^j n at most the positive cap."""
    while 4*n <= positive:
        n *= 4
    return n


def sparse_inputs(positive, low, negative, separate):
    assert 2*positive < low <= negative < 8*low
    caps = {1: 2*positive, 33: positive, 9: positive,
            25: negative, 4: negative, 16: 2*positive}
    if not separate:
        del caps[16]
    first = []
    for x in range(1, isqrt(2*negative) + 1):
        square = x*x
        residue = square % 48
        if square <= caps.get(residue, 0) or (residue in (1, 33) and square >= low):
            first.append(square)

    a, d, real = (1, 1, 1) if separate else (2, 3, 2)
    plus_shift, minus_shift = (18, 6) if separate else (0, 0)
    second = []
    for j in range(1, isqrt(positive // 8) + 1):
        if j % 3 == 0:
            continue
        term = 8*j*j
        second.extend(((term, d), (plus_shift - term, real)))
        if 2*term <= positive:
            second.append((2*term, a))
    for u in range(1, isqrt(negative // 2) + 1, 2):
        square = u*u
        second.append((minus_shift - 2*square, real))
        if 3*square <= negative and u % 8 in (3, 5):
            second.append((3*square, a))
        if 6*square <= negative:
            second.append((6*square, d))
    assert len(second) == len({term for term, _ in second})
    return first, second


def split(terms, shift):
    rows = {}
    for exponent, weight in terms:
        index, residue = divmod(exponent + shift, 48)
        if residue not in rows:
            rows[residue] = nmod_poly([], MODULUS)
        rows[residue][index] = weight
    return rows


def packed(positive, low, negative, separate):
    first, second = sparse_inputs(positive, low, negative, separate)
    assert 3*len(second) < MODULUS
    shift = 48 * (negative // 48 + 1)
    left = split(((square, 1) for square in first), 0)
    right = split(second, shift)
    requested = TARGETS if separate else {17, 31}
    result = {r: nmod_poly([], MODULUS) for r in requested}
    products = 0
    for r, a in left.items():
        for s, b in right.items():
            carry, output = divmod(r + s, 48)
            if output in requested:
                result[output] += (a*b).left_shift(carry)
                products += 1
    assert products == (11 if separate else 8)

    def read(n):
        index, residue = divmod(n + shift, 48)
        return int(result[residue][index])

    return read


def compatible_pairs():
    squares = {x*x % 48 for x in range(48)}
    shifts = {8, 16, 32, 6, 27, 10, 34, 4, 36}
    hits = {n: sorted((r, s) for r in squares for s in shifts if (r+s) % 48 == n)
            for n in TARGETS}
    assert sum(map(len, hits.values())) == 11
    for n in sorted(hits):
        print("Target, contributing square and shift residues", n, hits[n])


def direct(n, m, cap, sign):
    """Check each raw score by counting integer points at a single label."""
    def square(value):
        return value > 0 and isqrt(value)**2 == value

    a, d = (16, 8) if sign == 1 else (3, 6)
    ordinary = sum(square(n - coefficient*y*y)
                   for coefficient in (a, d)
                   for y in range(1, isqrt(n // coefficient) + 1))
    real = sum(square(m + 2*y*y) for y in range(1, isqrt(cap // 2) + 1))
    return ordinary, real


def compare_decisions(positive, low, negative, sample):
    """Time actual classification, including reads and excluding shared setup."""
    targets = list(range(17, positive+1, 48)) + list(range(low, negative+1, 48))
    for samples in (targets, [n for n, _, _ in sample]):
        tickets = []
        for n in samples:
            k = interval_count(n, positive if n <= positive else negative)
            tickets.append((n, (5+2*k, 7+2*k)))

        def split_test():
            read = packed(positive, low, negative, False)
            return [read(n) in passing for n, passing in tickets]

        def flint_test():
            return [bool(fmpz(n).is_prime()) for n in samples]

        def separate_test():
            return [independent(9, n, d, sign) for n, d, sign in sample]

        methods = [split_test, flint_test]
        if samples is not targets:
            methods.append(separate_test)
        expected = flint_test()
        timings = {method: [] for method in methods}
        for turn in range(9):
            for method in methods:
                start = process_time()
                decisions = method()
                timings[method].append(1000*(process_time() - start))
                assert decisions == expected
            methods = methods[1:] + methods[:1]
        print("Complete decisions, labels, primes, median CPU ms", len(samples), sum(expected),
              {method.__name__: round(median(times), 6) for method, times in timings.items()})


def controls():
    plus, minus = bands(3)
    positive = max(n for n, _, _ in labels(9, plus))
    negative_values = [n for n, _, _ in labels(9, minus)]
    low, negative = min(negative_values), max(negative_values)
    print("Reduced caps", positive, low, negative)
    compare_decisions(positive, low, negative, list(labels(9, plus + minus)))
    for separate in (False, True):
        first, second = sparse_inputs(positive, low, negative, separate)
        print("Separate scores, X and Y terms", separate, len(first), len(second))
    timings = [[], [], []]
    for turn in range(9):
        for method in range(3):
            index = (turn + method) % 3
            start = process_time()
            if index == 0:
                previous, offset = mixed_product(positive, negative)
            elif index == 1:
                combined = packed(positive, low, negative, False)
            else:
                read = packed(positive, low, negative, True)
            timings[index].append(1000*(process_time() - start))
    print("Median unsplit, combined and separate construction plus multiplication ms",
          *map(median, timings))
    for sign, lower, upper in ((1, 17, positive), (-1, low, negative)):
        totals = Counter()
        for n in range(lower, upper + 1, 48):
            m = rescaled(n, positive) if sign == 1 else n
            ticket = m + (18 if sign == 1 else 6)
            assert interval_count(m, upper) == 1
            assert (read(n), read(ticket)) == direct(n, m, upper, sign)
            assert combined(n) == int(previous[n + offset])
            t = min(read(n), 3)
            r = min(read(ticket), 3)
            accepted = t == 2 and r in (1, 2)
            k = interval_count(n, upper)
            old = int(previous[n + offset]) in (5 + 2*k, 7 + 2*k)
            assert accepted == old == bool(fmpz(n).is_prime())
            totals["labels"] += 1
            totals["T=2"] += t == 2
            totals["primes"] += accepted
            totals["scaled"] += n != m
            totals["saturated T or R"] += max(t, r) == 3
        print("Sign, complete checks", sign, dict(totals))


def support_bounds():
    # Divide term counts by H=2^166096403. Approximate all square roots
    # on the resulting constant scale, enclosing the approximation below.
    p = 2*805_306_367
    low = 2*2_147_483_650
    n = 2*3_758_096_374

    def root(numerator, denominator=1):
        precision = 1_000_000
        return Fraction(isqrt(numerator * precision**2 // denominator), precision)

    old_x = root(2*n)
    old_y = root(p, 16) + 2*root(p, 8) + (root(n, 3) + root(n, 6) + root(n, 2))/2
    new_x = ((2*root(2*p) + 2*root(n) + root(p))/6
             + (root(2*n) - root(low))/4)
    combined_x = new_x - root(2*p)/6
    new_y = (2*(root(p, 16) + 2*root(p, 8))/3
             + root(n, 3)/4 + (root(n, 6) + root(n, 2))/2)
    for x, y in ((old_x, old_y), (combined_x, new_y), (new_x, new_y)):
        print("Terms divided by H, each within 0.001", float(x), float(y))
    error = Fraction(1, 1000)
    term_cut = 1 - (new_x + new_y + 2*error)/(old_x + old_y - 2*error)
    pair_cut = 1 - (new_x + error)*(new_y + error)/((old_x - error)*(old_y - error))
    assert term_cut > Fraction(3376, 10000)
    assert pair_cut > Fraction(5661, 10000)
    print("Conservative savings in terms and pairs", float(term_cut), float(pair_cut))

    # Count cross-pairs remaining after dropping entire products of
    # incompatible residue classes. Use interval upper bounds for each row.
    x1 = (root(2*p) + root(2*n) - root(low))/6 + error
    x33 = (root(p) + root(2*n) - root(low))/12 + error
    x9 = root(p)/12 + error
    x25 = x4 = root(n)/6 + error
    x16 = root(2*p)/6 + error
    ordinary_16 = 2*root(p, 16)/3 + error
    small = root(p, 8)/3 + error
    y6 = root(n, 6)/2 + error
    y27 = root(n, 3)/4 + error
    y30 = root(n, 2)/6 + error
    y46 = root(n, 2)/3 + error
    combined_pairs = (x1*(ordinary_16 + small) + x9*small + x33*small
                      + x25*(small + y6) + x4*y27 + x1*y30 + x33*y46)
    separate_pairs = combined_pairs + (x4 + x16)*small
    baseline = (old_x - error)*(old_y - error)
    assert combined_pairs / baseline < Fraction(829, 10_000)
    assert separate_pairs / baseline < Fraction(911, 10_000)
    print("Upper bounds on fraction of cross-pairs after splitting",
          float(combined_pairs / baseline), float(separate_pairs / baseline))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    compatible_pairs()
    controls()
    support_bounds()
    print("Total CPU seconds", process_time()-start)
