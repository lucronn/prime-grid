"""Test whether pairs of ternary digit windows can predict a Proth return."""

from hashlib import sha256
from math import ceil, gcd, isqrt, log, log1p, prod, sqrt
from pathlib import Path
from random import Random
from statistics import median
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_return_control import DIGEST, SCREEN, SURVIVORS
from grid_return_derivative import high_valuations
from grid_return_rows import apply, axes, compile_join, verify_transpose
from grid_return_spectrum import search
from grid_return_supply import H, M, YEAR, make_grid, ordinary

DEPTH = 20
CUTOFF = 2**19
BUDGET = 1024
REMAINING = 9_651_516
EXPECTED = "70006086869aafb3f5eaf07759170856ac2d4ec3e9f321b7d0696e729c9d5c23"
OUTPUT = Path(__file__).with_suffix(".bits")


def primes(upper):
    marked = bytearray(upper + 1)
    for p in range(2, isqrt(upper) + 1):
        if not marked[p]:
            marked[p*p::p] = bytes([1]) * ((upper - p*p) // p + 1)
    return [p for p in range(2, upper + 1) if not marked[p]]


def cf_cost(num, den):
    total = 0
    while num:
        q, rem = divmod(den, num)
        total += q
        den, num = num, rem
    return total


def costs(q, m, h, depth):
    exponent = h * pow(2, m - 1 - depth, q - 1) % (q - 1)
    slope = pow(3, exponent, q)
    bound = []
    for _ in range(depth):
        bound.append(cf_cost(slope, q))
        slope = slope * slope % q
    return bound


def grouped_primes():
    all_primes = primes(CUTOFF)
    assert len(all_primes) == 43390
    selected = []
    other = []
    for q in all_primes:
        if q <= CUTOFF // 2:
            continue
        bound = costs(q, M, H, DEPTH)
        if 64 * (18 * max(bound) + 3) <= q:
            selected.append(q)
        else:
            other.append(q)
    for q in selected[::97] + other[::97]:
        assert fmpz(q).is_prime()
        independent = [cf_cost(pow(pow(3, H, q), pow(2, M-1-h, q-1), q), q)
                       for h in range(DEPTH, 0, -1)]
        assert costs(q, M, H, DEPTH) == independent
    assert (len(selected), len(other)) == (10170, 10220)
    print("New primes, selected and other", len(selected), len(other))
    probability = 1 / (M * log(2) * prod(1 - 1/q for q in all_primes))
    count = ceil(log(0.5) / log1p(-probability))
    print("Rough model 1 in, tests at 50%, seconds per test", 1 / probability, count, YEAR / count)
    return selected, other


def sorted_mask(keep, rows, cols):
    row_order = sorted(range(len(rows)), key=rows.__getitem__)
    col_order = sorted(range(len(cols)), key=cols.__getitem__)
    ordered = np.empty_like(keep)
    for i in range(0, len(rows), 256):
        chunk = np.unpackbits(keep[row_order[i:i+256]], axis=1, bitorder="little")
        ordered[i:i+256] = np.packbits(chunk[:, col_order], axis=1, bitorder="little")
    return ordered


def check_cells(before, intermediate, after, selected, other):
    rows, cols = make_grid()
    # Check the sorted bit order and divisor classes by direct substitution.
    rng = Random(12012)
    assert rows[1] == 7 and cols[0] == 1 and after[1, 0] & 1
    powers = {q: pow(2, M, q) for q in selected + other}
    totals = [0, 0, 0]
    while min(totals) < 48:
        i, j = rng.randrange(len(rows)), rng.randrange(len(cols))
        flag = 1 << (j % 8)
        if not (before[i, j // 8] & flag):
            continue
        status = int(bool(intermediate[i, j//8] & flag)) + int(bool(after[i, j//8] & flag))
        if totals[status] >= 48:
            continue
        d = rows[i] * cols[j]
        first = any((1 + d * powers[q]) % q == 0 for q in selected)
        second = any((1 + d * powers[q]) % q == 0 for q in other)
        assert status == int(not first) + int(not (first or second))
        totals[status] += 1
    print("Direct checks of selected hits, other hits and retained cells", totals)


def screen(selected, other):
    raw = SCREEN.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    before = np.frombuffer(raw, dtype=np.uint8).reshape(6144, 1024).copy()
    exclusions = search()
    assert len(exclusions) == 30
    for i, j, _ in exclusions:
        before[i, j//8] &= np.uint8(255 ^ (1 << (j % 8)))
    count = int(np.bitwise_count(before).sum())
    assert count == SURVIVORS - 30
    parts = axes()
    rows = [x*y for x in parts[0] for y in parts[1]]
    cols = [x*y for x in parts[2] for y in parts[3]]
    keep = np.full_like(before, 255)
    reverse = np.full((len(cols), len(rows)//8), 255, dtype=np.uint8)
    reversed_parts = parts[2:] + parts[:2]
    with TemporaryDirectory() as folder:
        join = compile_join(folder)
        forward = apply(join, parts, selected, keep)
        backward = apply(join, reversed_parts, selected, reverse)
        verify_transpose(keep, reverse)
        intermediate = before & sorted_mask(keep, rows, cols)
        forward += apply(join, parts, other, keep)
        backward += apply(join, reversed_parts, other, reverse)
        verify_transpose(keep, reverse)
        after = before & sorted_mask(keep, rows, cols)
    selected_hits = count - int(np.bitwise_count(intermediate).sum())
    left = int(np.bitwise_count(after).sum())
    assert not np.any(after & ~intermediate)
    print("Forward, reverse strike times in CPU seconds", forward, backward)
    print("Before, selected hits, other new hits, left", count, selected_hits, count-left-selected_hits, left)
    check_cells(before, intermediate, after, selected, other)
    assert selected_hits == 263_195 and left == REMAINING
    assert sha256(after).hexdigest() == EXPECTED
    return before, after, selected_hits


def overlap_test(before, after):
    # Choose partners using only the older mask. Score a cell once, in its own row.
    masks = [int.from_bytes(row.tobytes(), "little") for row in before]
    best = [0] * len(masks)
    partners = [-1] * len(masks)
    for i, first in enumerate(masks):
        for j in range(i + 1, len(masks)):
            count = (first & masks[j]).bit_count()
            if count > best[i]:
                best[i], partners[i] = count, j
            if count > best[j]:
                best[j], partners[j] = count, i
    assert min(best) > 0
    paired = before & before[partners]
    assert np.bitwise_count(paired).sum(axis=1).tolist() == best
    assert all(i != j for i, j in enumerate(partners))
    first = best.index(max(best))
    print("Best rows and starting overlap", first, partners[first], max(best))
    pair_left = int(np.bitwise_count(after[first] & after[partners[first]]).sum())
    assert (first, partners[first], max(best), pair_left) == (6118, 6143, 818, 743)
    total = np.bitwise_count(before).sum(axis=1).astype(np.int64)
    left = np.bitwise_count(after).sum(axis=1).astype(np.int64)
    assert min(total) > 1
    shared = np.array(best, dtype=np.int64)
    kept = np.bitwise_count(paired & after).sum(axis=1).astype(np.int64)
    assert (shared.sum(), kept.sum()) == (3_303_728, 3_129_945)
    for title, a, b in (("Matched", shared, kept), ("Other", total-shared, left-kept)):
        print(title, "entered, survived, fraction", a.sum(), b.sum(), b.sum()/a.sum())
    # Within each row, compare to assigning its observed removals uniformly.
    mean = (shared * left / total).sum()
    variance = (shared * left * (total-shared) * (total-left) / (total**2 * (total-1))).sum()
    print("Matched expected survivors, reference SD, residual", mean, sqrt(variance),
          (kept.sum()-mean)/sqrt(variance))

    def alive(mask, i, j):
        return bool(mask[i, j//8] & (1 << (j % 8)))

    group = [(i, j) for i, j, _ in high_valuations() if alive(before, i, j)]
    losses = sum(not alive(after, i, j) for i, j in group)
    assert (len(group), losses) == (167, 13)
    print("Ternary group entered, losses and expected losses", len(group), losses,
          len(group) * (1 - left.sum() / total.sum()))


def check_windows(selected):
    # Literal counts for a complete uniform draw, including repeated prime factors.
    tests = 0
    for q, n in [(29, 29**2), (127, 5*127), (1009, 1009), (65537, 65537),
                 *[(q, q) for q in selected[::2000]]]:
        x = np.arange(n, dtype=np.int64)
        for lag in (1, 5, 33, 173, 901):
            a = pow(3, lag, n)
            table = np.bincount(3 * (3*x//n) + 3*(a*x % n)//n, minlength=9)
            error = np.max(np.abs(9*table - n))
            assert q * error <= n * (18*cf_cost(a % q, q) + 3)
            tests += 1
    print("Exact paired histograms checked", tests)

    # Contrast the complement rule one square early with the true endpoint.
    groups = {True: [], False: []}
    for m in (4, 6, 8, 10, 12):
        e = 4095 << (m-1)
        for d in (1, 7, 13, 91):
            if d >= 2**m:
                continue
            n = 1 + (d << m)
            prime = bool(fmpz(n).is_prime())
            a = pow(3, e, n)
            assert (a == n - 1) == prime
            if not prime:
                assert gcd(a + 1, n) == 1
            x = np.arange(1, n, dtype=np.int64)
            for r in (1, 2, 4):
                width = 3**r
                reflected = width*x//n + width*((a*x) % n)//n == width-1
                count = int(reflected.sum())
                if prime:
                    assert count == n-1
                else:
                    assert count <= 2*(n//width)
            one_early = pow(3, e//2, n)
            passes = (3*x//n + 3*((one_early*x) % n)//n == 2)
            groups[prime].append(float(passes.mean()))
    for prime, values in groups.items():
        print("One square early, prime, cases, min/max pass rate",
              prime, len(values), min(values), max(values))


def limits(controls):
    ctx.prec = 128
    # One short block has relative error <= 3^length/n.
    assert arb(209_590_000) * arb(3).log() < (M-519) * arb(2).log()
    assert (M-1) > 316 * 2**DEPTH
    assert 2*(M+353) + 2 < 2**30
    assert 18 * 2**30 + 3 < 2**35
    # Eighth moment against the all-composite baseline with one hidden prime.
    delta = arb(1)/64
    ratio = (1 + arb(2)**(-281))**8 * ((1-delta)**(-7) + (1+delta)**(-7)) / 2
    bound = (ratio**BUDGET * (arb(14)/controls)**7).root(8)
    assert bound < arb("0.000437")
    print("Selection probability upper bound", bound)
    print("Endpoint 41-trit false pass union bound", 2*REMAINING/3**41)


def benchmark():
    rows, cols = make_grid()
    m = 2048
    moduli = [fmpz(1 + ((rows[-i] * cols[-i]) << m)) for i in range(1, 9)]
    e = fmpz(H) << (m-1)
    rng = Random(133)
    starts = [fmpz(rng.randrange(1, int(n))) for n in moduli]

    def probe(lag, width):
        answers = []
        for n, x in zip(moduli, starts):
            y = (pow(fmpz(3), lag, n) * x) % n
            answers.append(width*x//n + width*y//n == width-1)
        return answers

    methods = [lambda: ordinary(moduli), lambda: probe(e, 3**41), lambda: probe(e >> DEPTH, 3)]
    truth = [bool(n.is_prime()) for n in moduli]
    runs = [[] for _ in methods]
    for i in range(9):
        for index in (range(3) if i % 2 else reversed(range(3))):
            start = process_time()
            result = methods[index]()
            runs[index].append(1000 * (process_time()-start))
            if index < 2:
                assert result == truth
    print("Eight inputs at m=2048, direct, endpoint, early CPU ms", *map(median, runs))


def save(after):
    data = after.tobytes()
    if OUTPUT.exists():
        assert OUTPUT.read_bytes() == data
    else:
        with TemporaryDirectory(dir=OUTPUT.parent) as folder:
            path = Path(folder) / OUTPUT.name
            path.write_bytes(data)
            path.replace(OUTPUT)
    print("Checked mask SHA-256", EXPECTED)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions before saving the sieve")
    ctx.threads = 1
    selected, other = grouped_primes()
    before, after, controls = screen(selected, other)
    check_windows(selected)
    limits(controls)
    benchmark()
    overlap_test(before, after)
    save(after)
