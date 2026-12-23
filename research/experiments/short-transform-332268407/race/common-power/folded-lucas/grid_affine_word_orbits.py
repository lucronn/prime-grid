"""Prime indicators from two fixed rotation classes, plus a rank test for powering."""
from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations
from math import gcd, lcm
from random import Random
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_mat, nmod_poly
from gmpy2 import mpz, powmod

import grid_affine_word_shifts as grid


COUNT = 8_924_558
FIELD = 8_924_579


def moments(indices, size):
    """Nonzero indices, padded implicitly with zeros, in a prime field."""
    return tuple(sum(pow(i, j, FIELD) for i in indices) % FIELD for j in range(1, size+1))


def decode(words, total=COUNT, *, hit_count=None):
    """Invert the power sums given an exact count or a promise of at most len(words) hits."""
    if not 1 <= len(words) <= 4 or not 0 <= total < FIELD:
        raise ValueError("Use one through four moments and fewer labels than the field size")
    if hit_count is not None:
        if not 0 <= hit_count <= total:
            raise ValueError("Hit count is outside the grid")
        if hit_count > len(words):
            raise ValueError("More hits than supplied moments. Use more moments or subdivide the grid")
    if any(not 0 <= x < FIELD for x in words):
        raise ValueError("Use canonical residues")
    # Newton identities for X^k + c1 X^(k-1) + ... + ck.
    coefficients = [1]
    for j in range(1, len(words)+1):
        inner = sum(coefficients[i]*words[j-i-1] for i in range(j))
        coefficients.append(-inner*pow(j, -1, FIELD) % FIELD)
    roots = nmod_poly(coefficients[::-1], FIELD).roots()
    if sum(m for _, m in roots) != len(words):
        raise ValueError("The polynomial does not split")
    indices = tuple(sorted(int(x) for x, _ in roots if x))
    if any(i > total for i in indices) or moments(indices, len(words)) != tuple(words):
        raise ValueError("No compatible subset of the given size")
    if hit_count is not None and len(indices) != hit_count:
        raise ValueError("Recovered indices disagree with the hit count")
    return indices


def check_overflow():
    """Larger sets can have exactly the same moments as smaller, disjoint sets."""
    for actual, alias in [((1, 2, 6), (4, 5)), ((1, 2, 10, 14, 18), (4, 8, 16, 17))]:
        words = moments(actual, len(alias))
        assert decode(words) == alias
        for count in (len(actual), len(alias)-1):
            try:
                decode(words, hit_count=count)
            except ValueError:
                continue
            raise AssertionError("Accepted an inconsistent hit count")
    print("Both moment collisions detected with the count")


def orbit_flag(radix, degree):
    """Cut the two incoming edges at the even and odd powers of the radix."""
    n = radix**degree+1
    targets = {pow(radix, j, n): j % 2 for j in range(2*degree)}
    assert len(targets) == 2*degree
    pos = 1
    for steps in range(1, (n-1)//degree+1):
        pos = 3*pos % n
        if pos in targets:
            return targets[pos], steps
    raise AssertionError("No return to the generating orbit")


def solve_cells(radix, degree):
    """Solve the actual two-boundary equations, including nonunit and unrelated orbits."""
    n = radix**degree+1
    table = np.full(n, -1, dtype=np.int8)
    boundary = {pow(radix, j, n): 1-j%2 for j in range(2*degree)}
    for value in (1, 0):
        x = 1 if value else radix
        while table[x] < 0 and boundary.get(x, value) == value:
            for _ in range(degree):
                assert table[x] < 0
                table[x] = value
                x = x*radix**2 % n
            x = 3*x % n
    # Unrelated cycles may take any constant. Check every equation.
    table[table < 0] = 0
    indices = np.arange(1, n, dtype=np.int64)
    assert np.array_equal(table[indices], table[indices*radix**2 % n])
    assert all(table[x] == v for x, v in boundary.items())
    changed = indices[table[indices] != table[3*indices % n]]
    assert all(3*int(x) % n in boundary for x in changed)
    return int(table[radix*pow(3, -1, n) % n])


def reduced():
    checked = primes = cells = steps = 0
    indicators = []
    seen = set()
    for degree in (2, 4, 8, 16):
        for radix in range(2, 640, 2):
            n = radix**degree+1
            if n > 400_000:
                break
            two = radix & -radix
            if radix % 3 == 0 or radix//two >= two:
                continue
            flag, length = orbit_flag(radix, degree)
            assert flag == bool(fmpz(n).is_prime())
            assert flag == (pow(3, (n-1)//2, n) == n-1)
            power = pow(3, (n-1)//(2*degree), n)
            assert flag == (power in {pow(radix, j, n) for j in range(1, 2*degree, 2)})
            assert flag == solve_cells(radix, degree)
            if n not in seen:
                seen.add(n)
                indicators.append(flag)
            checked += 1
            primes += flag
            cells += n-1
            steps += length
    print("Layouts, prime layouts, distinct labels, cells, path steps",
          checked, primes, len(seen), cells, steps)
    labels = list(range(1, len(indicators)+1))
    controls = 0
    for subset in combinations(labels, 4):
        # Weighted sums use the boundary data, with no list of prime positions as input.
        words = tuple(sum(indicators[i-1]*i**j for i in subset) % FIELD for j in range(1, 5))
        truth = tuple(i for i in subset if indicators[i-1])
        hit_count = sum(indicators[i-1] for i in subset)
        assert decode(words, len(labels), hit_count=hit_count) == truth
        if len(truth) <= 2:
            assert decode(words[:2], len(labels), hit_count=hit_count) == truth
        controls += 1
    print("Weighted subset reconstructions", controls)


def shared_power():
    """Evaluate the projected diagonal and the normalized trace on reduced mixed grids."""
    grids = [(4, (1, 5, 7), 14, 14), (8, (1, 5), 20, 22),
             (8, (1, 5, 7), 24, 26), (16, (1, 5, 7, 11, 13), 64, 66)]
    for size, odd, start, first in grids:
        assert max(odd)**size < 2**(start-1)
        labels = []
        times = set()
        for k in range(first, 2*start+1, 2):
            degree = gcd(k, size)
            time = k-degree.bit_length()
            times.add(time)
            for u in odd:
                radix = u**(size//degree) << (k//degree)
                n = (u**size << k)+1
                assert radix**degree+1 == n
                targets = tuple(pow(radix, j, n) for j in range(1, 2*degree, 2))
                labels.append((n, degree, targets))
        assert min(times)+min(d.bit_length() for _, d, _ in labels) >= start
        modulus = mpz(lcm(*(n for n, _, _ in labels)))
        common = lcm(*odd)**size
        state = powmod(3, common << min(times), modulus)
        previous = min(times)
        diagonal = [0]*len(labels)
        traces = [0]*len(labels)
        for time in sorted(times):
            if time != previous:
                state = powmod(state, 1 << (time-previous), modulus)
            previous = time
            for i, (n, _, targets) in enumerate(labels):
                a = int(state % n)
                diagonal[i] += int(a in targets)
                traces[i] += sum(gcd(a-r, n)-1 for r in targets)
        truth = []
        for i, (n, _, _) in enumerate(labels):
            prime = bool(fmpz(n).is_prime())
            assert diagonal[i] == prime and traces[i] == (n-1)*prime
            if prime:
                truth.append(i+1)
        words = tuple(sum(mark*(i+1)**j for i, mark in enumerate(diagonal)) % FIELD
                      for j in range(1, 5))
        assert decode(words, len(labels), hit_count=sum(diagonal)) == tuple(truth)
        print("Common stream labels, times, verified primes, moments",
              len(labels), len(times), len(truth), words)


def cut_check(radix, degree, exponent, shifts):
    """Count the entries per low/high pair and verify the lifted operator rank bound."""
    side = radix**(degree//2)
    n = side**2+1
    scale = 3**abs(exponent)
    assert side <= scale**3 <= side**2
    # For integer coordinates a side of ceil(B^(1/3)) excludes every shorter relation.
    gap = 1
    while gap**3 < side:
        gap += 1
    capacity = 1+(side-1)//gap
    bound = len(shifts)*capacity
    x = np.arange(1, n, dtype=np.int64)
    left = np.zeros(n-1, dtype=np.int64)
    right = np.zeros_like(left)
    matrix = np.zeros((n-1, n-1), dtype=np.int64) if n <= 257 else None
    for j, coefficient in shifts:
        factor = pow(3, exponent, n)*pow(radix, j, n) % n
        y = factor*x % n
        rows = (x-1) % side*side + (y-1) % side
        cols = (x-1)//side*side + (y-1)//side
        left += np.bincount(rows, minlength=n-1)
        right += np.bincount(cols, minlength=n-1)
        if matrix is not None:
            matrix[rows, cols] += coefficient
    entries = len(shifts)*(n-1)
    assert left.max() <= bound and right.max() <= bound
    assert left.sum() == right.sum() == entries
    if matrix is not None:
        assert np.count_nonzero(matrix) == entries
        rank = nmod_mat((matrix % FIELD).tolist(), FIELD).rank()
        assert rank*bound**2 >= entries
        singular = np.linalg.svd(matrix.astype(float), compute_uv=False)
        assert singular[0] <= bound+1e-8
        assert abs(singular@singular-entries) < 1e-6
    return matrix is not None


def rank_controls():
    total = dense = 0
    for radix, degree in ((4, 4), (8, 2), (16, 2), (16, 4), (40, 2), (56, 2),
                          (128, 2), (2, 16), (4, 8), (256, 2)):
        side = radix**(degree//2)
        exponent = 1
        while 3**(3*exponent) < side:
            exponent += 1
        terms = [[(j, 1)] for j in range(2*degree)]
        terms.append([(j, 1) for j in range(1, 2*degree, 2)])
        terms.append([(j, (-1)**j) for j in range(2*degree)])
        for shifts in terms:
            for sign in (-1, 1):
                dense += cut_check(radix, degree, sign*exponent, shifts)
                total += 1
    print("Rotated cut checks, explicit ranks and singular values", total, dense)


def rank_limits():
    minimum = grid.floor_bits(913408)+32
    maximum = grid.floor_bits(1046528)+grid.SIZE//2+1
    assert minimum == 332_204_006
    log3 = arb(3).log()/arb(2).log()
    # Pure repeated squaring from 3 reaches the interval on square 26.
    assert maximum/6 < (1 << 26)*log3 < minimum/3
    assert (1 << 25)*log3 < minimum/6
    # Left-to-right powering of the common odd exponent uses its leading bits.
    odd_lcm = lcm(*(b//(b & -b) for b in grid.bases()))
    log_exponent = grid.SIZE*arb(odd_lcm).log()/arb(2).log()
    prefix = int((arb(2)**(log_exponent-log_exponent.floor()+25)).floor().unique_fmpz())
    assert (prefix//2)*log3 < minimum/6
    assert maximum/6 < prefix*log3 < minimum/3
    print("Common exponent prefix after 25 squares", prefix)
    # Half relative Frobenius error, m <= 2^24, and 1+B^(2/3) < 2 B^(2/3).
    exponent = minimum//3-27
    assert 3*exponent+3*27 <= minimum
    print("Minimum and maximum bits of log scale, rank above 2^", minimum, maximum, exponent)


def screened():
    rows = tuple(sorted(grid.bases()))
    with TemporaryDirectory() as directory, redirect_stdout(StringIO()):
        reference = grid.screen(rows)
        lib = grid.compile_square(directory)
        flags, _ = grid.batch_screen(lib, rows, reference)
        del reference
        grid.extra_depth(rows, flags)
    assert int(flags.sum()) == COUNT
    return rows, flags


def coordinates(rows, flags, ids):
    cuts = np.cumsum(flags.sum(axis=1))
    answer = []
    for idx in ids:
        r = int(np.searchsorted(cuts, idx))
        offset = idx-1-(int(cuts[r-1]) if r else 0)
        answer.append((rows[r], int(np.flatnonzero(flags[r])[offset])+1))
    return tuple(answer)


def target(words, hit_count=None):
    if words is not None:
        ids = decode(words, hit_count=hit_count)
    rows, flags = screened()
    if words is not None:
        if hit_count is None:
            print("Conditional on at most", len(words), "hits. Supply --hit-count with S0 to check.")
        print("Compatible indices and coordinates (b,k)", ids, coordinates(rows, flags, ids))
        return
    by_order = Counter()
    for g in range(1, grid.COUNT.bit_length()):
        selected = flags[:, (1 << g)-1::2 << g]
        by_order[g+5] = int(selected.sum())
    assert sum(by_order.values()) == COUNT
    assert min(by_order) == 6 and max(by_order) == 24
    print("Rotation order bits, labels", sorted(by_order.items()))
    times = []
    for h in sorted({(b & -b).bit_length()-1 for b in rows}):
        mask = np.zeros(grid.COUNT, dtype=bool)
        for b, active in zip(rows, flags, strict=True):
            if b & -b == 1 << h:
                mask |= active
        k = np.flatnonzero(mask)+1
        # Adjacent even columns differ by 32 in K and at most 18 in log2(m).
        bits = np.zeros_like(k)
        for g in range(1, grid.COUNT.bit_length()):
            bits[(k & -k) == 1 << g] = g+5
        t = h*grid.SIZE+grid.STEP*k-bits
        assert (bits >= 6).all() and (np.diff(t) > 0).all()
        times.append((len(t), int(t[0]), int(t[-1])))
    assert min(a for _, a, _ in times) == 10*grid.SIZE+26
    assert max(z for _, _, z in times) == 17*grid.SIZE+grid.SIZE//2-24
    print("Distinct power times, first, last", sum(k for k, _, _ in times),
          times[0][1], times[-1][2])
    rng = Random(2310)
    cases = [(1, COUNT), (1, 2, COUNT-1, COUNT)]
    for k in range(5):
        cases.extend(tuple(sorted(rng.sample(range(1, COUNT+1), k))) for _ in range(32))
    for ids in cases:
        for width in (2, 4):
            if len(ids) <= width:
                assert decode(moments(ids, width), hit_count=len(ids)) == ids
    pair = cases[0]
    print("Planted survivor cases", len(cases), "pair words and coordinates",
          moments(pair, 2), coordinates(rows, flags, pair))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--decode", type=int, nargs="+", metavar="WORD",
                        help="recover up to k marks from k supplied power sums, k <= 4")
    parser.add_argument("--hit-count", type=int, help="exact zeroth moment S0 for --decode")
    args = parser.parse_args()
    if args.hit_count is not None and args.decode is None:
        parser.error("--hit-count requires --decode")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    assert fmpz(FIELD).is_prime() and COUNT < FIELD < 1 << 24
    if args.decode is None:
        check_overflow()
        reduced()
        shared_power()
        rank_controls()
        rank_limits()
    try:
        target(args.decode, args.hit_count)
    except ValueError as error:
        parser.error(str(error))
    print("CPU seconds", round(process_time()-started, 4))
