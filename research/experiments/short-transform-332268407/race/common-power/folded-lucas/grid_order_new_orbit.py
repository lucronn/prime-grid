"""Test the visible character orbit and rank rational shifts on a frozen grid."""
from bisect import bisect_left
from collections import Counter, defaultdict
from ctypes import CDLL, c_uint, c_uint64, c_void_p
from hashlib import sha256
from itertools import combinations_with_replacement
from math import comb, gcd, isqrt, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_affine_word_twist_density import progression
from grid_order_new import M, SIDE, screen_with_counts
from grid_order_new_diagonal import DIGESTS
from grid_strip_holdout import small_primes


ORDER = 12*M
LIMIT = 4096
OLD_BITS = 38
NEW_BITS = 40
FINAL_BITS = 44
MASK40 = "912cd9e796a609f871e43eefa8e4006ff738e9102b228c61b172eecae76415e7"
MASK_EXTRA = "29138954f79c3516cb701609a00656a5fd7557887972a480413ff4d3c371b6a8"


def small_orbits():
    """Enumerate every power, its three translates and the six visible exceptions."""
    cases = Counter()
    positions = checks = 0
    for r in range(11, 101, 2):
        if r % 3 == 0:
            continue
        delta = int(fmpz(2).jacobi(r))
        for m in (1, 3, 9, 27):
            order = 12*m
            w = r**(2*m)
            n = w*w-w+1
            roots = (-1, w, 1-w)
            seen = set()
            total = 0
            for j in range(order):
                x = pow(r, j, n)
                sign = fmpz(1-x).jacobi(n)
                expected = delta if j % (6*m) == 3*m else 1
                assert sign == (expected if j else 0)
                checks += 1
                if pow(x, 3, n) == n-1:
                    continue
                translates = [(e+3*e*e*pow(x-e, -1, n)) % n for e in roots]
                for y in (x, *translates):
                    assert y not in seen
                    seen.add(y)
                    value = int(fmpz(y**3+1).jacobi(n))
                    assert value == (delta if j % (2*m) == m else 1)
                    total += value
            assert len(seen) == 4*(order-3) and total == 4*(order-9+6*delta)
            z = r**m
            t = (z+pow(z, -1, n)) % n
            for e in roots:
                for root in (t, -t):
                    y = e*(1+root) % n
                    assert y not in seen and fmpz(y**3+1).jacobi(n) == 1
                    seen.add(y)
                    total += 1
            assert total % 4 == 2
            positions += len(seen)
            cases[delta, bool(fmpz(n).is_prime())] += 1
    print("Visible controls by sign and primality, differences, positions", cases, checks, positions)


def small_shifts():
    """Check the compressed product, its character and every composite rejection."""
    tested = units = rejected = composites = 0
    for m in (1, 3, 9):
        order = 12*m
        for r in range(11, 90, 2):
            if r % 3 == 0:
                continue
            n = r**(4*m) - r**(2*m) + 1
            powers = [pow(r, j, n) for j in range(order)]
            prime = bool(fmpz(n).is_prime())
            caught = False
            for a in range(2, 1+isqrt(r)):
                if a**order >= n:
                    break
                for b in range(1, a):
                    if gcd(a, b) != 1:
                        continue
                    shift = a*pow(b, -1, n) % n
                    terms = [(pow(shift*x, 3, n)+1) % n for x in powers]
                    target = (1-pow(shift, order, n)) % n
                    assert prod(terms) % n == pow(target, 3, n)
                    symbols = [int(fmpz(t).jacobi(n)) for t in terms]
                    if gcd(target, n) > 1:
                        assert not prime and 0 in symbols
                        caught = True
                    else:
                        assert sum(symbols) % 4 == (order-1+fmpz(target).jacobi(n)) % 4
                        units += 1
                    tested += 1
            rejected += caught
            composites += not prime
    print("Shift products, units, composites caught, composites", tested, units, rejected, composites)


def rank(primes, counts):
    """Sum the per-prime counts. A position hit twice makes this an upper bound."""
    scores = np.zeros((LIMIT, LIMIT), dtype=np.uint32)
    trials = np.asarray(primes, dtype=np.uint64)
    assert len(primes) == len(counts) and counts.dtype == np.uint32 and counts.flags.c_contiguous
    with TemporaryDirectory() as temp:
        lib = Path(temp)/"orbit.so"
        run(["rtk", "proxy", "clang++", "-std=c++17", "-shared", "-fPIC",
             "-O3", "-Wall", "-Wextra", "-Werror", str(Path(__file__).with_suffix(".cpp")),
             "-o", str(lib)], check=True)
        score = CDLL(str(lib)).score_shifts
        score.argtypes = [c_void_p, c_void_p, c_uint, c_uint, c_uint64, c_void_p]
        assert score(trials.ctypes.data, counts.ctypes.data, len(primes), LIMIT,
                     ORDER, scores.ctypes.data) == 0
    denominators = np.arange(1, LIMIT+1)
    eligible = 0
    for a, row in enumerate(scores, 1):
        row[np.gcd(a, denominators) != 1] = 0
        eligible += int(fmpz(a).euler_phi()) if a > 1 else 0
    positive = np.count_nonzero(scores)
    assert eligible == 5_100_019 and LIMIT.bit_length()-1 == 12
    assert positive == 712_123 and int(scores.sum()) == 66_234_037
    assert 12*ORDER < 332_395_404
    print("Reduced shifts, positive, maximum upper bound", eligible, positive, scores.max())
    return scores


def strikes(q, left, right, live):
    """Independent join via sixth powers, excluding the roots of order two."""
    target_rows = defaultdict(list)
    for j, v in enumerate(right):
        target_rows[pow(v, 6*M, q)].append(j)
    result = set()
    for i, u in enumerate(left):
        for j in target_rows.get(-pow(u, -6*M, q) % q, ()):
            if live[i,j]:
                w = pow(u*right[j], 2*M, q)
                if w != q-1:
                    assert (w*w-w+1) % q == 0
                    result.add((i,j))
    return result


def winner(primes, counts, scores, left, right, live):
    best = 0
    winners = []
    while int(scores.max()) >= max(1, best):
        i, j = np.unravel_index(scores.argmax(), scores.shape)
        a, b = int(i)+1, int(j)+1
        covered = set()
        trials = []
        bound = 0
        for q, count in zip(primes, counts, strict=True):
            if pow(a, ORDER, q) == pow(b, ORDER, q):
                cells = strikes(q, left, right, live)
                assert len(cells) == count
                covered.update(cells)
                bound += len(cells)
                trials.append(q)
        assert bound == scores[i,j]
        scores[i,j] = 0
        print("Checked shift, bound, union, primes", a, b, bound, len(covered), trials)
        if len(covered) > best:
            best = len(covered)
            winners = []
        if len(covered) == best:
            winners.append((a,b))
    print("Best distinct count, winners, next upper bound", best, winners, scores.max())
    assert best == 557 and winners == [(2244, 713)] and scores.max() == 511
    return winners[0]


def model_limit(known, library_bits, split, ceiling):
    """Upper-bound inverse survival under independent uniform units at each q."""
    start = 1 << FINAL_BITS
    end = 1 << split
    scale = 1 << 64
    # Round every reciprocal term upward before summing.
    low = arb(sum((scale*4*M+q-2)//(q-1) for q in known))/scale
    a = (arb(start)/ORDER).log()
    b = (arb(end)/ORDER).log()
    middle = 2*arb(start)/(start-1)*(1/b+(b/a).log())
    tail = arb(4*M)*library_bits/(split*(end-1))
    largest = arb(4*M)/((1 << NEW_BITS)-1)
    inverse = ((low+middle+tail)/(1-largest)).exp()
    print("Bits to express library bound, split, masses, modeled multiplier cap",
          library_bits.bit_length(), split, *(float(v) for v in (low, middle, tail, inverse)))
    assert inverse < arb(ceiling)


def ball_size(dimension, radius):
    return sum(comb(dimension,j)*2**j*comb(radius,j) for j in range(radius+1))


def sparse_controls():
    """Check exactly which small family members have a four-term obstruction."""
    cases = Counter()
    for m in (3, 9):
        dimension = 4*m
        size = ball_size(dimension, 2)
        possible = [q for q in range(12*m+1, size, 12*m) if fmpz(q).is_prime()]
        for r in range(11, 90, 2):
            if r % 3 == 0:
                continue
            n = r**(4*m)-r**(2*m)+1
            # Opposite terms cancel, and equal sums correspond to the same vector.
            atoms = [0]+[s*r**j for j in range(dimension) for s in (-1,1)]
            values = {a+b for a,b in combinations_with_replacement(atoms, 2)}
            assert len(values) == size and max(values)-min(values) < n
            marked = False
            for q in possible:
                if n % q == 0:
                    marked = True
                    assert len({v % q for v in values}) < size
            prime = bool(fmpz(n).is_prime())
            assert not (prime and marked)
            cases[prime, marked] += 1
    print("Reduced labels by primality and guaranteed four-term coverage", cases)


def sparse_limits(extra):
    for h, split, ceiling in ((4,114,"24.30"), (8,202,"91.64"), (16,368,"337.23"),
                              (32,683,"1227.67"), (43,892,"2126.1")):
        dimension = 4*M
        detectable = ball_size(dimension, h//2)
        print("Term limit, guaranteed screening bits", h, detectable.bit_length()-1)
        formulas = comb(ORDER+h-1, h-1)
        model_limit(extra, formulas*dimension*(h-1).bit_length(), split, ceiling)


def main():
    small_orbits()
    small_shifts()
    left, right, primes, first, counts = screen_with_counts(NEW_BITS, OLD_BITS)
    old = bisect_left(primes, 1 << OLD_BITS)
    live = (first == 0) | (first > old)
    final = first == 0
    assert sha256(live).hexdigest() == DIGESTS[OLD_BITS] and sha256(final).hexdigest() == MASK40
    assert (int(counts.sum()), int(counts.max()), primes[counts.argmax()]) == (348699,191,295606616077)
    print("Trial count, original survivors, final survivors", len(primes), live.sum(), final.sum())
    for name, mask in (("raw", None), ("old", live), ("new", final)):
        groups = np.zeros(8, dtype=np.int64)
        v = np.array(right) % 8
        for i, u in enumerate(left):
            row = u*v % 8
            groups += np.bincount(row if mask is None else row[mask[i]], minlength=8)
        print("Base mod eight", name, groups[1::2], "negative", groups[3]+groups[5])
    scores = rank(primes[old:], counts[old:])
    a, b = winner(primes[old:], counts[old:], scores, left, right, live)
    # Fix a single shift before checking the next four bits.
    trial = [p for p in small_primes(1 << (FINAL_BITS//2)) if ORDER % p]
    extended = progression(ORDER, 1, FINAL_BITS, trial)
    assert extended[:len(primes)] == primes
    extra = extended[len(primes):]
    selected = [q for q in extra if pow(a, ORDER, q) == pow(b, ORDER, q)]
    print("Next eligible primes and matches", len(extra), selected)
    covered = set()
    for q in selected:
        assert fmpz(q).is_prime()
        cells = strikes(q, left, right, final)
        print("Further matches, first cell", q, len(cells), min(cells))
        covered.update(cells)
    for i, j in covered:
        final[i,j] = False
    assert len(covered) == 19 and sha256(final).hexdigest() == MASK_EXTRA
    print("Further confirmed rejections, still unresolved", len(covered), final.sum())
    expected = SIDE**2*prod(1-4*M/(q-1) for q in primes)
    print("Model count through 40 bits", expected)
    model_limit(selected, 12*ORDER, 48, "1.818")
    model_limit(extra, 12*ORDER*5_100_019, 71, "6.829")
    model_limit(extra, 17*ORDER*(1 << 33), 82, "10.298")
    sparse_controls()
    sparse_limits(extra)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    main()
    print("CPU seconds excluding compilation", process_time()-start)
