"""Small-order screens, a word-field determinant, and new high-valuation divisors."""
from collections import Counter
from hashlib import sha256
from itertools import pairwise
from math import isqrt, lcm, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fmpz_mod_ctx, fmpz_mod_mat, fmpz_mod_poly_ctx

from grid_parallel_sqholdout import BOUND, SURVIVING, survivor_flags as frozen
from grid_parallel_sqjoint import halves
from grid_parallel_sqperiod import repeat_hits
from grid_parallel_sqprimitive import LAST, ROWS, WIDTH, exponents
from grid_parallel_sqsplits import strips
from grid_strip_holdout import small_primes

TOP = 300_000_000
S, T = 10, 6
Q = 27 * 2**59 + 1
ZETA = pow(5, 27, Q)
FILE = Path(__file__).with_suffix(".u32le")
DIGEST = "b98a5dbcfc0e72a5410d7bc502a33ab018a3d8d4c32a0e7113fbf65e8911a97a"
MASK_DIGEST = "c375676d874e408094fbcd9fbf045ce85285f6fc729795168b3dec80b28bd568"
SURVIVORS = 6_830_674
POLYS = fmpz_mod_poly_ctx(Q)


def survivor_flags():
    data = FILE.read_bytes()
    if sha256(data).hexdigest() != DIGEST:
        raise ValueError("Unexpected high-valuation divisors")
    flags = frozen()
    flags[np.frombuffer(data, dtype="<u4")[::2]-1] = 0
    return flags


def order_mark(p, ell, level):
    """True iff the ell-part of ord_p(5) is at least ell**level."""
    power = ell**level
    if (p-1) % power:
        return False
    exponent = p-1
    while exponent % power == 0:
        exponent //= ell
    return pow(5, exponent, p) != 1


def bounds(positions):
    assert len(positions) == SURVIVING
    first, last = map(int, [positions[0], positions[-1]])
    min_a = 4*exponents(last)[0]+2
    min_b = 4*first+2
    assert (first, last, min_a, min_b) == (9, 52_397_571, 74, 38)
    assert fmpz(Q).is_prime() and Q < 2**64
    assert pow(ZETA, 2**58, Q) == Q-1
    period = 3*2**59
    possible = range(1+period, 2**64, period)
    assert len(possible) == 10 and [p for p in possible if fmpz(p).is_prime()] == [Q]
    assert not list(repeat_hits(Q, tuple(strips())))
    print("First, last, minimum valuations, q, zeta", first, last, min_a, min_b, Q, ZETA)
    upper = 4*(7+6*(332_192_826*arb(2).log()/6).log())
    assert upper < 448
    print("Reciprocal-sum numerator bound", float(upper))
    risk = SURVIVING*arb(448)/(3*2**59)
    assert risk < arb("1.78e-9")
    print("Single threshold, simultaneous model bound", float(risk))
    for s, t, size in ((22, 14, 1), (26, 16, 64), (36, 23, SURVIVING)):
        paired = SURVIVING*(arb(448)+size*arb(448)**2/12)/(2**s*3**t)
        print("Joint thresholds, batch size, model bound", s, t, size, float(paired))


def cycles(n):
    """Enumerate additive orders on reduced grids by their prime-power factors."""
    assert n.bit_length() <= 154
    groups = [(1, 1)]
    for prime, e in fmpz(n).factor():
        p = int(prime)
        order = p-1
        for divisor, _ in fmpz(order).factor():
            q = int(divisor)
            while order % q == 0 and pow(5, order//q, p) == 1:
                order //= q
        powers = [(1, 1)]
        for j in range(1, e+1):
            if pow(5, order, p**j) != 1:
                order *= p
            assert pow(5, order, p**j) == 1
            powers.append((order, (p-1)*p**(j-1)))
        groups = [(lcm(d, h), population*size)
                  for d, population in groups for h, size in powers]
    counts = Counter()
    for d, population in groups:
        assert population % d == 0
        counts[d] += population//d
    assert sum(d*count for d, count in counts.items()) == n
    return counts


def initial(counts, root):
    """Leading term of the characteristic polynomial at root, via cycles."""
    degree, coefficient = 0, 1
    for length, count in counts.items():
        value = (pow(root, length, Q)-1) % Q
        if value == 0:
            reduced = length
            while reduced % Q == 0:
                reduced //= Q
            degree += count*(length//reduced)
            value = reduced*pow(root, -1, Q) % Q
        coefficient = coefficient*pow(value, count, Q) % Q
    assert coefficient
    return degree, coefficient


def dense_checks():
    for n in (13, 37, 73, 97, 169):
        matrix = fmpz_mod_mat(n, n, fmpz_mod_ctx(Q))
        for i in range(n):
            matrix[5*i % n, i] = 1
        charpoly = matrix.charpoly()
        counts = cycles(n)
        for level in (2, 3, 5, 59):
            root = pow(ZETA, 2**(59-level), Q)
            shifted = charpoly(POLYS.gen()+root)
            m = next(i for i in range(n+1) if shifted[i])
            assert (m, int(shifted[m])) == initial(counts, root)
    print("Independent dense polynomial checks", 20)


def decode(terms, stats, budget=2):
    """Recover simple roots, splitting when low-degree truncation gives zero."""
    degree = sum(m for _, m, _ in terms)
    if degree > budget:
        stats["overflow"] += 1
        if len(terms) == 1:
            return set()
        mid = len(terms)//2
        return decode(terms[:mid], stats, budget) | decode(terms[mid:], stats, budget)
    x = POLYS.gen()
    lowest = prod((c*(x+r)**m for r, m, c in terms), start=POLYS.one())
    assert lowest.degree() == degree
    if degree:
        stats["degree "+str(degree)] += 1
    return {-int(root) % Q for root, m in lowest.roots() if m == 1}


def reduced():
    dense_checks()
    stats = {level: Counter() for level in (3, 10, 59)}
    for height in range(7, 36, 2):
        halves_by_base = halves(height)
        row = halves_by_base[2]+halves_by_base[3]
        table = {item.r: cycles(int(item.n)) for item in row}
        for level, counts in stats.items():
            root = pow(ZETA, 2**(59-level), Q)
            eligible = [item for item in row if item.a >= level]
            terms = [(item.r, *initial(table[item.r], root)) for item in eligible]
            expected = {item.r for item in eligible if item.n.is_prime()}
            assert {r for r, m, _ in terms if m == 1} == expected
            assert decode(terms, counts) == expected
            counts["labels"] += len(terms)
            counts["primes"] += len(expected)
            counts["marked composites"] += sum(m > 1 for r, m, c in terms)
            if level == 59 and height == 33:
                assert expected == {4, 5}
    for level, counts in stats.items():
        print("Reduced cutoff", level, dict(counts))


def progression(step):
    """Primes in the sparse class p = 1 (mod step), BOUND < p <= TOP."""
    start = (BOUND-1)//step+1
    flags = np.ones((TOP-1)//step-start+1, dtype=bool)
    for p in small_primes(isqrt(TOP)):
        if step % p:
            flags[(-pow(step, -1, p)-start) % p::p] = False
    return (1+step*(start+np.flatnonzero(flags))).tolist()


def sparse_scan(folder, primes, flags, lower=BOUND, upper=TOP):
    """Reuse the strip geometry, retaining all hits in the frozen population."""
    assert 1_000_000 <= lower < upper <= 536_838_145
    source = Path(__file__).with_name("grid_parallel_sqlines.cpp").read_text()
    for old, new in (("limit <= 70000000", f"limit <= {upper}"), ("entry |= 2;", "")):
        assert source.count(old) == 1
        source = source.replace(old, new)
    (folder/"scan.cpp").write_text(source)
    exe = folder/"scan"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
         "-fsanitize=signed-integer-overflow", "-fno-sanitize-recover=all",
         folder/"scan.cpp", "-o", exe], check=True)
    mask = np.ones(WIDTH*ROWS, dtype=np.uint8)
    np.subtract(1, flags, out=mask[:LAST])
    mask.reshape(WIDTH, ROWS).T.copy().tofile(folder/"initial")
    np.array(primes, dtype="=u4").tofile(folder/"primes")
    run(["rtk", "proxy", exe, folder/"initial", folder/"primes", folder/"records",
         str(upper), str(lower)], check=True)
    hits = np.fromfile(folder/"records", dtype="=u4").reshape(-1, 2)
    return sorted(map(tuple, hits.tolist()))


def validate(hits, flags, primes):
    assert len(hits) == len(set(hits))
    support = set(primes)
    for r, p in hits:
        assert p in support and flags[r-1] == 1
        v, g = exponents(r)
        assert g == 1
        assert (1+pow(2, 4*v+2, p)*pow(3, 4*r+2, p)) % p == 0
    grid = tuple(strips())
    peak = Counter(p for r, p in hits).most_common(1)[0]
    print("Peak prime and hits", peak)
    for p in [peak[0], *primes[::len(primes)//10]]:
        original = sorted(repeat_hits(p, grid))
        assert [r for r in original if flags[r-1]] == [r for r, prime in hits if prime == p]
        if p == peak[0]:
            gaps = Counter(b-a for a, b in pairwise(original))
            assert gaps == {372041: 74, 207146: 68, 164895: 65}
            print("Peak original hits, first position, spacings", len(original), original[0], gaps)
    unique = {}
    for r, p in hits:
        unique.setdefault(r, p)
    data = np.array(list(unique.items()), dtype="<u4").tobytes()
    flags[np.array(list(unique))-1] = 0
    packed = np.packbits(flags, bitorder="little")
    print("Excluded, remaining", len(unique), int(flags.sum()))
    print("Witness, mask SHA256", sha256(data).hexdigest(), sha256(packed).hexdigest())
    assert int(flags.sum()) == SURVIVORS
    assert sha256(data).hexdigest() == DIGEST and sha256(packed).hexdigest() == MASK_DIGEST
    return data


def calibration(positions, primes, hits):
    indexed = {p: [] for p in primes}
    for r, p in hits:
        indexed[p].append(r)
    for check_order in (False, True):
        side = []
        for ell, level in ((2, S), (3, T)):
            chosen = [p for p in primes if (p-1) % ell**level == 0 and
                      (not check_order or order_mark(p, ell, level))]
            rows = [r for p in chosen for r in indexed[p]]
            predicted = SURVIVING*sum(4/(p-1) for p in chosen)
            print("Order test, base, primes, predicted, observed incidences, distinct",
                  check_order, ell, len(chosen), round(predicted, 3), len(rows), len(set(rows)))
            side.append(np.searchsorted(positions, np.unique(rows)))
        for size in (1, 64, 1024):
            left, right = (np.unique(rows//size) for rows in side)
            print("Group size, groups on each side, both",
                  size, len(left), len(right), len(np.intersect1d(left, right)))


def full():
    flags = frozen()
    positions = (np.flatnonzero(flags)+1).astype(np.uint32)
    bounds(positions)
    primes = sorted(set(progression(3*2**S)) | set(progression(4*3**T)))
    assert all(BOUND < p <= TOP and fmpz(p).is_prime() for p in primes)
    with TemporaryDirectory() as tmp:
        hits = sparse_scan(Path(tmp), primes, flags)
    calibration(positions, primes, hits)
    data = validate(hits, flags, primes)
    if not FILE.exists():
        with FILE.open("xb") as stream:
            stream.write(data)
    assert FILE.read_bytes() == data and np.array_equal(survivor_flags(), flags)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.prec = 144
    ctx.threads = 1
    start = process_time()
    full()
    reduced()
    print("Python process CPU seconds", round(process_time()-start, 3))
