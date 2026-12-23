"""Which additions to the original 35 marks can pass every finite prime screen?

Translate by varying the middle prime c. A marked offset z excludes the
center residue -z modulo p. If every prime has a free residue, CRT gives
translations passing any finite screen, without promising simultaneous
primality. A prime larger than the number of marks always has a free residue.
"""

from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt

from prime_thirteen_directions import COLUMNS, FIRST, ROWS, STEP
from prime_thirteen_holdout_check import prime
from structure import primes_through


CENTER = FIRST + 6 * STEP
GRID = {(r - 6) * STEP + x: (r + 1, x) for r in ROWS for x in COLUMNS}
PRIMES = primes_through(len(GRID))


def cells(offsets):
    """One-based picture rows and signed columns, in increasing number order."""
    return [GRID[z] for z in sorted(offsets)]


def residues(marks, p):
    return set(range(p)) - {-z % p for z in marks}


def admissible(marks):
    return all(len({z % p for z in marks}) < p for p in PRIMES if p <= len(marks))


def original():
    def trial(n):
        return n > 1 and all(n % k for k in range(2, isqrt(n) + 1))

    saved = {z for z in GRID if prime(CENTER + z)}
    assert saved == {z for z in GRID if trial(CENTER + z)}
    assert len(saved) == 35 and min(GRID) in saved
    # A multiple of a screening prime can itself be prime only at a small
    # start. The top left cell is required, so positive copies start at ≥ 2.
    offsets = [z - min(GRID) for z in sorted(saved)]
    for first in range(2, len(GRID) + 1):
        assert not all(trial(first + z) for z in offsets)
    return saved


def completions(saved):
    """Two moduli give an upper bound. Check each candidate against all primes."""
    single = {z for z in GRID if admissible(saved | {z})}
    choices = {p: residues(saved, p) for p in PRIMES}
    fixed = {p: min(a) for p, a in choices.items() if len(a) == 1}
    assert fixed == {2: 1, 3: 1, 5: 3, 17: 4}
    columns = {z for z in GRID if all((z + fixed[p]) % p for p in (2, 3, 5))}
    assert single == {z for z in columns if (z + fixed[17]) % 17}
    assert len(columns) == 65 and len(single) == 61
    print("Saved, possible additions, blocked", len(saved), len(single - saved), len(GRID) - len(single))
    print("Columns", sorted({GRID[z][1] for z in columns}), "lost at 17", cells(columns - single))

    # Any feasible mask must avoid a full residue class at each of 19 and
    # 23. At 29, each choice for 19 already removes an entire class.
    assert [p for p in PRIMES if not residues(single, p)] == [19, 23, 29]
    for p in (19, 23):
        for a in sorted(choices[p]):
            blocked = {z for z in single if (a + z) % p == 0}
            print("Modulus, center, losses", p, a, cells(blocked))
            if p == 19:
                assert residues(single - blocked, 29)

    masks = []
    for a, b in product(sorted(choices[19]), sorted(choices[23])):
        mask = {z for z in single if (a + z) % 19 and (b + z) % 23}
        assert saved <= mask and admissible(mask)
        masks.append(mask)
        print("Center mod 19 and 23, size, omissions", a, b, len(mask), cells(single - mask))
    assert sorted(map(len, masks)) == [56, 56, 57, 58]
    assert all(a - b and b - a for a, b in combinations(masks, 2))
    return single, masks


def pair_check(saved, single, masks):
    """Check whether pair compatibility suffices for arbitrary-size subsets."""
    conflicts = [set(pair) for pair in combinations(sorted(single - saved), 2)
                 if not admissible(saved.union(pair))]
    contested = sorted(set().union(*conflicts))
    free = single - saved - set(contested)
    assert (len(conflicts), len(contested), len(free)) == (10, 8, 18)
    # Even including all free marks, each conflict-free choice inside the
    # eight contested sites fits one of the four admissible masks.
    hist = Counter()
    for n in range(len(contested) + 1):
        for subset in combinations(contested, n):
            marks = saved.union(free, subset)
            compatible = not any(edge <= marks for edge in conflicts)
            assert compatible == any(marks <= mask for mask in masks)
            if compatible:
                hist[n] += 1
    assert hist == {0: 1, 1: 8, 2: 18, 3: 15, 4: 6, 5: 1}
    print("Incompatible pairs", [cells(edge) for edge in conflicts])
    print("Free additions", len(free), "contested counts", sorted(hist.items()),
          "possible subsets", hist.total() * 2**len(free))


def witness(choices):
    """Choose the least permitted center residue at each prime and apply CRT."""
    center, period = 0, 1
    for p, allowed in choices.items():
        shift = (min(allowed) - center) * pow(period, -1, p) % p
        center += period * shift
        period *= p
    return center, period


def forced_geometry(best):
    """Combine just the singleton choices, then exhibit a full CRT witness."""
    pairs = sum(z > 0 and -z in best for z in best)
    assert pairs == 15
    choices = {p: residues(best, p) for p in PRIMES if p <= len(best)}
    fixed = {p: a for p, a in choices.items() if len(a) == 1}
    center, period = witness(fixed)
    assert (center, period) == (105_563_225_623, 303_946_317_210)
    assert center - 9 * STEP > len(GRID)
    factors = {r: gcd(center + r * STEP, period) for r in range(-10, 11)}
    forced = {r: g for r, g in factors.items() if g > 1}
    assert forced == {-9: 17 * 23, -8: 31 * 37, -7: 41, 7: 19 * 29, 8: 17}
    print("Opposite pairs", pairs, "required center", center, "modulo", period)
    print("Forced center-line divisors by row relative to the middle", forced)

    center, period = witness(choices)
    assert all(gcd(center + z, period) == 1 for z in best)
    print("Full local witness center", center, "modulo", period)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    saved = original()
    single, masks = completions(saved)
    pair_check(saved, single, masks)
    forced_geometry(max(masks, key=len))
