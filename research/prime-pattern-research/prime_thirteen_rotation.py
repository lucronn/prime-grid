"""Find all opposite prime pairs about a prime in a 13 by 13 square."""

from collections import Counter
from fractions import Fraction
from math import comb, gcd, prod
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

from flint import fmpz

from prime_line_13 import indices
from prime_thirteen import SIZE
from prime_thirteen_directions import FIRST, STEP, windows
from prime_thirteen_holdout_check import prime
from prime_thirteen_rectangles import odd_blocks
from structure import primes_through

AXIS = range(-6, 7)
RADIUS = 6 * STEP + 6
ORIGINAL = FIRST + 6 * STEP


def marks(center, step):
    """Use signed arithmetic offsets so rotation is negation."""
    return {r * step + x for r in AXIS for x in AXIS
            if fmpz(center + r * step + x).is_prime()}


def matches(sites, step):
    pairs = sorted(k for k in sites if k > 0 and -k in sites)
    vertical = [k for k in pairs if k % step == 0]
    other = [k for k in pairs if k % step]
    return vertical, other


def shuffle(eligible, hits, available_pairs):
    """Count every sample by the number of complete and half-filled pairs."""
    singles = eligible - 2 * available_pairs
    law = Counter()
    for both in range(available_pairs + 1):
        for one in range(available_pairs - both + 1):
            need = hits - 2 * both - one
            if 0 <= need <= singles:
                ways = comb(available_pairs, both) * comb(available_pairs - both, one)
                law[both] += ways * 2**one * comb(singles, need)
    assert law.total() == comb(eligible, hits)
    for k in range(available_pairs + 1):
        # Alternatively, choose k specified complete pairs, then fill freely.
        count = sum(n * comb(t, k) for t, n in law.items())
        expected = comb(available_pairs, k) * comb(eligible - 2*k, hits - 2*k) if hits >= 2*k else 0
        assert count == expected
    return law


def line_census():
    wheel = prod(primes_through(719))
    counts, corners, live = Counter(), Counter(), Counter()
    examples = []
    expected = Counter()
    for first, step in windows():
        center = first + 6 * step
        sites = marks(center, step)
        assert sites == {r*step+x for r in AXIS for x in AXIS if prime(center+r*step+x)}
        vertical, other = matches(sites, step)
        assert len(vertical) == 6 and 0 in sites
        assert all(d % 6 == 0 and d % step in (6, step - 6) for d in other)
        side = {k for k in sites if k % step}
        eligible = {r*step+x for r in AXIS for x in AXIS if x and gcd(center+r*step+x, wheel) == 1}
        assert side <= eligible
        available = matches(eligible, step)[1]
        law = shuffle(len(eligible), len(side), len(available))
        for t, ways in law.items():
            expected[t] += Fraction(ways, law.total())
        count = len(other)
        counts[count] += 1
        live[len(available)] += 1
        if {6*step - 6, 6*step + 6} <= set(other):
            corners[count] += 1
        examples.append((count, center, step, len(sites), other, available))
        if (first, step) == (FIRST, STEP):
            print("Original", center, "side primes", len(side), "eligible", len(eligible),
                  "vertical", vertical, "side", other, "available", available)
            print("Original possible edge pair counts", sorted(law.items()), "of", law.total())
            print("Original paired endpoints", [(center-k, center+k) for k in vertical+other])
            saved = count
    assert counts.total() == 596 and corners.total() == 2 and sum(expected.values()) == 596
    print("Full lines by edge pairs", sorted(counts.items()), "with both diagonals", sorted(corners.items()))
    print("After 719, possible pairs", sorted(live.items()))
    print("Shuffle expected lines", [(t, float(n)) for t, n in sorted(expected.items())])
    leaders = {(c, d, 6, e) for e, c, d, *_ in examples if e >= saved}
    assert saved == 3 and max(counts) == saved and len(leaders) == 8
    print("Full lines at or above original", sorted(leaders))
    return {(6, e): n for e, n in counts.items()}, leaders


def score_masks(sieve, centers, distances):
    """Bit slices add pair indicators simultaneously across all odd center positions."""
    planes = [0] * len(distances).bit_length()
    for d in distances:
        left = sieve >> ((RADIUS - d) // 2)
        right = sieve >> ((RADIUS + d) // 2)
        carry = centers & left & right
        for j, plane in enumerate(planes):
            planes[j] = plane ^ carry
            carry &= plane
        assert not carry
    groups = [centers]
    for plane in planes:
        high = [mask & plane for mask in groups]
        groups = [a ^ b for a, b in zip(groups, high, strict=True)] + high
    assert not any(groups[len(distances)+1:])
    return groups[:len(distances)+1]


def grid_census():
    # The left edge may contain the exceptional primes 2 or 3. Count
    # the entire short prefix directly before using the mod-6 rule.
    counts = Counter()
    leaders = []
    for c in range(RADIUS+1, RADIUS+14):
        sites = marks(c, STEP)
        if 0 in sites:
            v, e = matches(sites, STEP)
            print("Small-endpoint case", c, v, e)
            counts[len(v), len(e)] += 1
            assert len(v) + len(e) < 9

    for left, length, sieve in odd_blocks():
        # A bit indexes the smallest entry c - RADIUS of a square.
        size = min(length, (SIZE - 2*RADIUS - left)//2 + 1)
        if size <= 0:
            break
        centers = (sieve >> (RADIUS//2)) & ((1 << size) - 1)
        if left == 1:
            centers &= ~((1 << 7) - 1)
        vertical = score_masks(sieve, centers, [i*STEP for i in range(1, 7)])
        edge = score_masks(sieve, centers, [abs(i*STEP + 6) for i in AXIS])
        for v, vm in enumerate(vertical):
            if not vm:
                continue
            for e, em in enumerate(edge):
                if not em:
                    continue
                mask = vm & em
                if not mask:
                    continue
                counts[v, e] += mask.bit_count()
                if v + e >= 9 or e >= 8:
                    for i in indices(mask):
                        c = left + 2*i + RADIUS
                        sites = marks(c, STEP)
                        assert 0 in sites and (v, e) == tuple(map(len, matches(sites, STEP)))
                        leaders.append((v+e, c, v, e, len(sites)))
    totals = Counter()
    for (v, e), n in counts.items():
        totals[v+e] += n
    print("Prime centers", counts.total(), "scores", sorted(totals.items()))
    for v in range(7):
        print("Vertical", v, "edge counts", [counts[v, e] for e in range(14)])
    print("High scores", len(leaders), sorted(leaders, reverse=True)[:30])
    assert sum(n for (v, e), n in counts.items() if v == 6) == 1
    assert totals[9] == 12 and totals[10] == 2 and max(totals) == 10
    assert len(leaders) == 15 and (8, 215_914_493, 0, 8, len(marks(215_914_493, STEP))) in leaders
    return counts, {(c, STEP, v, e) for _, c, v, e, _ in leaders}


def replay(lines, grid):
    """Compare all bins and every high scoring center with a direct odd sieve."""
    root = Path(__file__).resolve().parent
    with TemporaryDirectory() as folder:
        output = Path(folder) / "rotation"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-pedantic",
             Path(__file__).with_suffix(".cpp"), "-o", output], check=True, timeout=30)
        log = check_output([output], cwd=root, text=True, timeout=60)
    for name, (counts, leaders) in (("lines", lines), ("grid", grid)):
        observed = {}
        hits = set()
        for row in log.splitlines():
            group, kind, *values = row.split()
            if group != name:
                continue
            if kind == "bin":
                v, e, number = map(int, values)
                observed[v, e] = number
            elif kind == "hit":
                hits.add(tuple(map(int, values)))
            else:
                assert kind == "centers" and values[-2:] == ["small", "0"]
        assert counts == observed and leaders == hits
        print("Replay agrees", name, sum(counts.values()), "centers", len(hits), "high scores")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    replay(line_census(), grid_census())
