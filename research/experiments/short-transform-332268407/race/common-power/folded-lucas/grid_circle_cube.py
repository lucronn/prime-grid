"""Locate a prime-times-square mark with one parity query per Boolean cut."""
from collections import Counter
from math import gcd, isqrt
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_circle_offset import norm_counts
from grid_companion_powers import viewer_sieve
from mersenne_grid_selection import LAST

Q = 24*5*7*11
RESIDUE = 17
PHI = 8*4*6*10
POWER = 332_192_797
DEPTH = 24
ROWS = (1, 841, 2641, 3481, 5041, 7681)


def rates():
    log_x = POWER*arb(2).log()
    log_end = log_x+arb(2*Q).log()
    digits = (log_x+arb(Q).log())/arb(10).log(), log_end/arb(10).log()
    assert 100_000_000 < digits[0] < digits[1] < 100_000_001
    assert sum(gcd(r, Q) == 1 for r in range(Q)) == PHI
    assert Q < 10_000 and gcd(RESIDUE, Q) == 1
    cutoff = 1 << 96
    w = log_x-2*arb(cutoff).log()
    assert w > arb(8*10**9).log()
    lower = arb(Q)/PHI*(1-256*PHI/(840*log_x))/log_end
    upper = arb(Q)/PHI*(1+256*PHI/(840*w))/w
    series = arb.pi()**2/6
    for p in (2, 3, 5, 7, 11):
        series *= 1-arb(1)/(p*p)
    extra = (series-1)*upper+arb(128*Q)/cutoff
    print("log10 endpoints", *digits)
    print("Prime lower, upper, extra upper per vertex", lower, upper, extra)
    return lower, upper, extra


def prize_bounds():
    lower, upper, extra = rates()
    size = 1 << DEPTH
    good = size*lower-size*(size-1)*upper*(upper+extra)
    bad = size*extra
    first = good*(1+(1-good-bad)+(1-good-bad)**2)
    assert good > arb("0.2248959") and bad < arb("0.00797735")
    assert first > arb("0.52976709")
    print("One cube good lower, bad upper, first of three lower", good, bad, first)
    print("Seconds per query with half of one year reserved for proof", 365*86400/(2*(3+DEPTH)))


def draw(power, depth, rng):
    """The fixed seed in the replay is for small controls only."""
    width = 1 << (power-6)
    start = (1 << power)+rng.randrange(width)
    steps = [width+rng.randrange(width) for _ in range(depth)]
    return start, steps


def verify_finalist(n):
    """With the real cap set to n, primality requires one solution in each form."""
    a, b, real = norm_counts(n, n)
    return a, b, len(real)


def row_residues():
    odd = {x*x % Q for x in range(1, Q, 2) if x % 3}
    even = {y*y % Q for y in range(4, Q, 4) if y % 3}
    rows = sorted(r for r in odd if (RESIDUE-r) % Q in even)
    assert tuple(rows) == ROWS
    print("Individual square residues, matching pairs", len(odd), len(even), len(rows))


def rows(top):
    """X exponents increase, Y exponents are reflected about the query index."""
    limit = isqrt(Q*top+RESIDUE)
    left = {r: bytearray(top//8+1) for r in ROWS}
    right = {r: bytearray(top//8+1) for r in ROWS}
    for x in range(1, limit+1, 2):
        u, r = divmod(x*x, Q)
        if r in left:
            left[r][u//8] |= 1 << (u%8)
    for y in range(4, limit+1, 4):
        v, s = divmod(y*y, Q)
        r = (RESIDUE-s) % Q
        if r in right:
            j = top-v-(r+s-RESIDUE)//Q
            if j >= 0:
                right[r][j//8] |= 1 << (j%8)
    return [(int.from_bytes(left[r], "little"), int.from_bytes(right[r], "little")) for r in ROWS]


def locate(start, steps, table, cap):
    """Return one marked vertex of an odd cube, recording all queried parities."""
    top = start+sum(steps)
    assert top <= cap
    mask = (1 << (top+1))-1
    prefixes = []
    for x, reverse_y in table:
        values = [x & mask]
        for delta in steps:
            shifted = values[-1] << delta
            values.append(values[-1] ^ (shifted & mask))
        prefixes.append((values, reverse_y))

    def query(depth, offset):
        return sum((xs[depth] & (ys >> offset)).bit_count() for xs, ys in prefixes) % 2

    offset = cap-top
    answers = [query(len(steps), offset)]
    if answers[0] == 0:
        return None, answers
    # Omitting the next binomial keeps the upper half, including its step.
    for i in reversed(range(len(steps))):
        keep = query(i, offset)
        answers.append(keep)
        if not keep:
            offset += steps[i]
    return cap-offset, answers


def add_extras(primes, start):
    """Add p*h^2 marks with h>1 and even exponent of p in h."""
    maximum = Q*(start+len(primes)-1)+RESIDUE
    marks = primes.copy()
    for h in range(2, isqrt(maximum//RESIDUE)+1):
        if gcd(h, Q) != 1:
            continue
        step = h*h
        first = (-RESIDUE*pow(Q, -1, step)-start) % step
        for i in range(first, len(marks), step):
            p = (Q*(start+i)+RESIDUE)//step
            if not fmpz(p).is_prime():
                continue
            multiplier = h
            odd = False
            while multiplier % p == 0:
                odd = not odd
                multiplier //= p
            if not odd:
                assert not marks[i]
                marks[i] = 1
    return marks


def independent_marks(cap, check_viewer):
    maximum = Q*cap+RESIDUE
    primes = np.fromiter((fmpz(Q*i+RESIDUE).is_prime() for i in range(cap+1)), np.uint8)
    if check_viewer:
        assert maximum <= LAST
        data = viewer_sieve(maximum, f"""
            process.stdout.write(primeProgression(last,{cap+1},{Q}).reverse());
        """)
        assert np.array_equal(np.frombuffer(data, np.uint8), primes)
    return add_extras(primes, 0), primes


def all_coefficients(table, cap):
    """Small-grid check of every unshifted Gaussian coefficient."""
    answer = 0
    for x, reversed_y in table:
        while x:
            bit = x & -x
            answer ^= reversed_y >> (bit.bit_length()-1)
            x ^= bit
    return np.frombuffer(answer.to_bytes(cap//8+1, "little"), np.uint8)


def check_path(start, steps, marks, result, answers):
    """Independent indicator table. Each fold includes repeated labels with multiplicity."""
    levels = [marks]
    for d in steps:
        levels.append(levels[-1][:-d] ^ levels[-1][d:])
    assert answers[0] == levels[-1][start]
    if not answers[0]:
        assert result is None and len(answers) == 1
        return
    position = start
    for keep, level, delta in zip(answers[1:], reversed(levels[:-1]), reversed(steps), strict=True):
        assert keep == level[position+delta]
        if keep:
            position += delta
    assert result == position and marks[position]


def controls(power, depth, trials, seed, viewer=False):
    rng = Random(seed)
    samples = [draw(power, depth, rng) for _ in range(trials)]
    cap = max(a+sum(steps) for a, steps in samples)
    start = process_time()
    table = rows(cap)
    setup_time = process_time()-start
    marks, prime = independent_marks(cap, viewer)
    computed = np.unpackbits(all_coefficients(table, cap), bitorder="little")
    assert np.array_equal(computed[:cap+1][::-1], marks)
    total = Counter()
    elapsed = 0
    first = []
    for a, steps in samples:
        start = process_time()
        result, answers = locate(a, steps, table, cap)
        elapsed += process_time()-start
        check_path(a, steps, marks, result, answers)
        total["queries"] += len(answers)
        if result is None:
            total["even"] += 1
            continue
        n = RESIDUE+Q*result
        counts = verify_finalist(n)
        assert (counts == (1, 1, 1)) == bool(prime[result])
        total["prime" if prime[result] else "extra"] += 1
        if len(first) < 3:
            first.append((n, counts))
    print("Power, depth, cubes, positions incl. repeats, cap", power, depth, trials, trials << depth, cap)
    print("Prime, mark counts in entire interval", int(prime.sum()), int(marks.sum()))
    print("Results, first, setup and packed query CPU", total, first, round(setup_time, 6), round(elapsed, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 150
    ctx.threads = 1
    prize_bounds()
    row_residues()
    controls(15, DEPTH, 12, 2310, viewer=True)
    controls(17, 7, 160, 9699690)
