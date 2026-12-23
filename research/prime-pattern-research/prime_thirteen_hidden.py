"""Recover the location using only the four off-axis matches, then open the lines."""
from itertools import combinations, product
from math import gcd, isqrt, prod
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import numpy as np
from flint import fmpz
from gmpy2 import is_prime

from prime_thirteen_compatibility import GRID, original, residues, witness
from prime_thirteen_junction import A, B, GAP, PIVOT, INDEX, TERMS, ALL, U, V, SIDE, picture
from prime_thirteen_radial import build
from prime_thirteen_records import trial_table
from structure import primes_through


LOW = 7*GAP + 7
HIGH = 536_838_145 - 6 - 5*GAP
QS = list(primes_through(719))
AXES = {r*GAP for r in ALL}
ORIGINAL = {z-GAP for z in GRID}
MATCHES = {(1, 1), (1, 10), (5, 1), (5, 8)}
EIGHT = {x*GAP + y*step for x, y in MATCHES for step in (A, B)}
NINTH = 5*GAP + 5*A
NINE = EIGHT | {NINTH}
REPEAT = 616_908_199


def marked():
    grids = []
    for step, multiplier in ((A, U), (B, V)):
        offsets = {(x-INDEX)*GAP + y*step for x, y in SIDE}
        marks = {z for z in offsets if fmpz(PIVOT+z).is_prime()}
        assert marks == {(x-INDEX)*GAP+y*step for x, y in picture(multiplier) & SIDE}
        grids.append(marks)
    shared = {(x-INDEX, y) for x, y in picture(U) & picture(V) & SIDE}
    assert shared == MATCHES
    distant = set.union(*grids)
    nearby = {z-GAP for z in original()} - AXES
    assert (len(EIGHT), len(distant), len(nearby), len(AXES)) == (8, 45, 22, 38)
    assert EIGHT < distant and min(EIGHT) > HIGH
    assert len(nearby | distant | AXES) == 105
    assert HIGH - LOW + 1 == 536_477_773 and LOW < PIVOT < HIGH
    return distant, nearby


def blocks(marks, lower, upper):
    """Sieve successive blocks of length 19 primorial in a separate implementation."""
    period = prod(q for q in QS if q <= 19)
    assert period == 9_699_690
    ok = np.ones(period, dtype=bool)
    for q in QS:
        if q <= 19:
            for z in marks:
                ok[-z % q::q] = False
    base = np.flatnonzero(ok).astype(np.int32)
    filters = []
    for q in QS:
        if q > 19:
            valid = np.ones(q, dtype=bool)
            for z in marks:
                valid[-z % q] = False
            filters.append((q, valid))
    if upper > np.iinfo(np.int32).max:
        base = base.astype(np.int64)
    for start in range(lower//period*period, upper+1, period):
        block = base+start
        block = block[(lower <= block) & (block <= upper)]
        for q, valid in filters:
            block = block[valid[block % q]]
        yield block


def exact_matches():
    with TemporaryDirectory() as folder:
        binary = build(folder, "prime_thirteen_hidden")
        raw = run([binary], stdout=PIPE, check=True, timeout=30).stdout
    candidates = np.frombuffer(raw, dtype="<u4")
    assert np.array_equal(candidates, np.concatenate(list(blocks(EIGHT, LOW, REPEAT))))
    assert np.all(candidates[1:] > candidates[:-1])
    later = candidates[candidates > HIGH]
    assert [int(x) for x in later if all(fmpz(int(x)+z).is_prime() for z in NINE)] == [REPEAT]
    candidates = candidates[candidates <= HIGH]
    print("Both screens through 719", len(candidates))
    order = sorted(EIGHT)
    winners = [int(x) for x in candidates if all(fmpz(int(x)+z).is_prime() for z in order)]
    assert winners == [int(x) for x in candidates if all(is_prime(int(x)+z) for z in reversed(order))]
    assert PIVOT in winners and len(winners) == 24 and len(candidates) == 127_608
    print("Exact matches", len(winners), winners[:40])
    return winners


def open_lines(winners, distant):
    extra = sorted(distant - EIGHT)
    marks = {}
    for x in winners:
        matches = {z for z in distant | AXES if fmpz(x+z).is_prime()}
        assert matches == {z for z in distant | AXES if is_prime(x+z)}
        marks[x] = matches
        counts = [sum((i-INDEX)*GAP in matches for i in TERMS),
                  sum(i*A in matches for i in range(14)), sum(i*B in matches for i in TERMS)]
        print("Pivot, three lines and extra marks", x, counts, len(matches - AXES - EIGHT))
    rivals = [marks[x] for x in winners if x != PIVOT]
    best = [z for z in extra if all(z not in rival for rival in rivals)]
    assert rivals and best == [NINTH]
    print("Unique extra prime", PIVOT+best[0])
    assert sum(all(is_prime(x+z) for z in NINE) for x in winners) == 1
    counts = [sum(z in rival for rival in rivals) for z in extra]
    print("Rivals sharing additional marks", sorted(counts))


def trial_check():
    """Prove the nine clue primes in both pictures by division up to square root."""
    divisors = trial_table(REPEAT + max(NINE))
    for pivot in (PIVOT, REPEAT):
        for z in NINE:
            n = pivot+z
            assert n%2 and np.all(n % divisors[:divisors.searchsorted(isqrt(n), side="right")])
    print("All 18 clue values passed trial division")


def first_copy(marks, lower, upper):
    order = sorted(marks)
    for candidates in blocks(marks, lower, upper):
        for x in map(int, candidates):
            hit = all(fmpz(x+z).is_prime() for z in order)
            assert hit == all(is_prime(x+z) for z in reversed(order))
            if hit and x != PIVOT:
                return x
    raise ValueError("No alternative through " + str(upper))


def check_nine():
    witnesses = {}
    for removed in sorted(NINE):
        x = first_copy(NINE - {removed}, LOW, HIGH)
        assert not is_prime(x+removed)
        witnesses[removed] = x
    print("Omitted offset and alternative pivot", witnesses)
    x = first_copy(NINE, HIGH+1, 10**10)
    assert x == REPEAT
    print("First later recurrence", x)
    return x


def compare(pivot):
    """Verify the full displayed grids with two prime libraries."""
    grids = []
    for step in (A, B):
        positions = {(i, j): pivot+(i-INDEX)*GAP+j*step for i in TERMS for j in TERMS}
        primes = {p for p,n in positions.items() if fmpz(n).is_prime()}
        assert primes == {p for p,n in positions.items() if is_prime(n)}
        grids.append(primes)
    common = set.intersection(*grids) & SIDE
    counts = tuple(sum(is_prime(pivot+i*step) for i in range(lo,hi+1))
                   for step,lo,hi in ((GAP,-7,5), (A,0,13), (B,0,12)))
    assert all(is_prime(pivot+z) for z in NINE)
    assert (counts, len(common)) == (((13,14,13),4) if pivot==PIVOT else ((0,0,3),7))
    print("Pivot, line counts, side overlaps", pivot, counts, len(common))
    return grids


def screen(marks):
    """All starts via CRT, pruning by interval after each prime."""
    # A mark near the lower endpoint might equal a screening divisor.
    # They are checked exactly before using residue exclusion elsewhere.
    boundary = max(LOW, max(QS)+1-min(marks))
    small = set(range(LOW, boundary))
    a, m = [0], 1
    history = {}
    for q in QS:
        allowed = residues(marks, q)
        if m <= HIGH:
            inv = pow(m, -1, q)
            a = [x+m*((y-x)*inv % q) for x in a for y in allowed]
            m *= q
            a = [x for x in a if x <= HIGH and (x >= boundary or x+m <= HIGH)]
        else:
            a = [x for x in a if x % q in allowed]
        small = {x for x in small if all((x+z) % q or x+z == q for z in marks)}
        count = len(small) + sum((HIGH-x)//m - (boundary-1-x)//m for x in a)
        history[q] = count
        if count <= 5:
            assert not small and m > HIGH
            print("Marks, divisor, alive", len(marks), q, sorted(a))
        if count == 1:
            assert a == [PIVOT]
            return history
    raise AssertionError("No unique pivot")


def completions(full):
    primes = [q for q in QS if q <= len(full | ORIGINAL)]
    forced = {q: residues(full, q) for q in primes if len(residues(full, q)) == 1}
    assert forced == {2: {1}, 3: {1}, 5: {3}, 17: {12}, 19: {16}, 23: {12}, 29: {4}, 31: {23}}
    assert all(residues(full - {13*A}, q) == a for q, a in forced.items())
    p, m = witness(forced)
    assert (p, m) == (PIVOT, 200_360_130)
    assert all(any(not is_prime(first+z-min(full)) for z in full) for first in range(2,max(primes)+1))
    assert all((step+q) % m != p for step,q in ((A,17),(B,19)))
    for step, lo, hi in ((GAP,-10,8), (A,-2,15), (B,-1,16)):
        print("Step and forced divisors", step, {j: gcd(p+j*step,m) for j in range(lo,hi+1)
                                                 if gcd(p+j*step,m)>1})
    assert all(residues(full | {13*B}, q) for q in primes)
    single = {z for z in ORIGINAL-full if gcd(p+z,m)==1}
    overfull = [q for q in primes if not residues(full | single, q)]
    assert len(single) == 20 and overfull == [37, 41]
    layouts = []
    for a, b in product(sorted(residues(full,37)), sorted(residues(full,41))):
        extra = {z for z in single if (a+z) % 37 and (b+z) % 41}
        layout = full | extra
        assert all(residues(layout,q) for q in primes)
        layouts.append(extra)
        print("Residues at 37,41 and size", a, b, len(extra)+35,
              "omissions", [GRID[z+GAP] for z in sorted(single-extra)])
    assert set.union(*layouts) == single
    maximal = [extra for extra in layouts if not any(extra < other for other in layouts)]
    # Inclusion-exclusion on the power sets of the distinct maximal completions.
    total = sum((-1)**(k+1) * 2**len(set.intersection(*group))
                for k in range(1,len(maximal)+1) for group in combinations(maximal,k))
    assert sorted(map(len,maximal)) == [16,17,17,17,18,18] and total == 532_480
    print("Distinct maximal layouts and possible subsets", len({frozenset(x) for x in maximal}), total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact checks")
    distant, nearby = marked()
    open_lines(exact_matches(), distant)
    repeat = check_nine()
    trial_check()
    for x in (PIVOT, repeat):
        compare(x)
    assert gcd(repeat,GAP) == 1
    primes = primes_through(25_000)
    print("Thirteen divisors", [next(q for q in primes if (repeat+i*GAP)%q == 0)
                                for i in range(-7,6)])
    full = distant | nearby | AXES
    for marks in (distant, distant | nearby, full):
        print("History", screen(marks))
    completions(full)
