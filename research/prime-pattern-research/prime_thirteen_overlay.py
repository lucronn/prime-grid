"""Confirm every high overlap after removing the small-divisor filter."""
from collections import Counter
from hashlib import sha256
from math import comb, gcd, isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gmpy2 import is_prime

from prime_thirteen_frontier import (
    CENTER, END, LIMIT, LINE, SAVED, SITES, STEP, fmpz, marks, primes_through,
)

FIRST = 14_933_617
SIDE = SAVED & ~CENTER
LEADERS = ((6_320_047, 57), (53_038_957, 1014), (124_780_627, 203))
NEIGHBORS = ((174_353_107, 986), (396_973_207, 304))
PRIMES = tuple(primes_through(isqrt(END)))


def pixels(start, k):
    return [start+r*k*STEP+c for r, c in SITES]


def census(target, pattern, threshold):
    sites = sorted((r-1, x+6) for r, x in marks(pattern))
    data = "".join(f"{r} {c}\n" for r, c in sites)
    out = run([target], check=True, text=True, input=data, capture_output=True)
    records = [tuple(map(int, line.split())) for line in out.stdout.splitlines()]
    assert len(set(records)) == len(records)
    full = sum(END-12*k*STEP-12 for k in range(1, LIMIT+1))
    assert full == 399_602_830_237
    classes = Counter()
    visited = 0
    for a in range(1, STEP+1):
        bound = sum((pattern & col).bit_count() for c, col in enumerate(LINE) if gcd(a+c, STEP) == 1)
        if bound >= threshold:
            classes[bound] += 1
            count = (END-12-a)//STEP
            visited += sum(max(0, count-12*k+1-int(a<=13)) for k in range(1, LIMIT+1))
    assert visited == int(out.stderr.split()[-1])
    print("Total, regular scored, small, classes", full, visited, 13*LIMIT, sorted(classes.items()))
    assert all(a > 13 and k <= LIMIT for a, k in records)
    # Only the first row could contain a prime equal to a wheel divisor.
    for k in range(1, LIMIT+1):
        for a in range(1, 14):
            hits = sum(bool(is_prime(a+r*STEP*k+c)) for r, c in sites)
            if hits >= threshold:
                records.append((a, k))
    return records


def trial(n):
    for p in PRIMES:
        if p*p > n:
            break
        if n % p == 0:
            return False
    return n > 1


def side_report(rows):
    alternatives = [r for r in rows if r[-2:] != (FIRST, 1)]
    assert len(alternatives) == 635 and max(r[0] for r in alternatives) == 20
    assert sorted(r[-2:] for r in alternatives if r[0] == 20) == list(NEIGHBORS)
    empty = {r for r in alternatives if r[2] == 0}
    blocked = {r for r in alternatives if gcd(r[-2]+6, STEP*r[-1]) > 1}
    wheel = {r for r in alternatives if gcd(r[-2]+6, STEP) > 1}
    assert wheel < blocked < empty and (len(wheel), len(blocked), len(empty)) == (501, 506, 508)
    print("Empty without a common divisor", sorted(empty-blocked))
    for a, k in NEIGHBORS:
        common = gcd(a+6, STEP*k)
        print("Neighbor leader, common divisor and missed side positions", a, k, common,
              [(r, x) for r, x in marks(SIDE) if not trial(a+(r-1)*k*STEP+x+6)])
        assert a+6 > common > 1
    print("Also full leaders", [r for r in alternatives if r[-2:] in LEADERS])
    eligible = [n for n in range(STEP) if all(gcd(n+c, STEP) == 1 for c in (0, 4, 10, 12))]
    assert len(eligible) == 378 and sum(gcd(n+6, STEP) == 1 for n in eligible) == 96
    for score in (18, 19, 20):
        group = [r for r in alternatives if r[0] == score]
        print("Side score, number, empty, highest central count", score, len(group),
              sum(r in empty for r in group), max(r[2] for r in group))


def row_check(rows):
    for scores in ((24,), (25,), (26,), (24, 25, 26)):
        group = [(a, k) for hits, *_, a, k in rows if hits in scores]
        count = [sum(not trial(a+6+i*k*STEP) for a, k in group) for i in range(13)]
        print("Scores, missing by row, rank of twelfth", scores, count, 1+sum(n > count[11] for n in count))
    expected = 3*4*2/13**2
    two = comb(3, 2)*comb(4, 2)/comb(13, 2)**2
    print("Mean shared misses and chance of at least one under row shuffle", expected, expected-two)


def report(records, pattern, threshold):
    saved_values = {n for n in pixels(FIRST, 1) if trial(n)}
    rows = []
    for a, k in records:
        data = pixels(a, k)
        assert 1 <= min(data) and max(data) <= END
        live = [bool(fmpz(n).is_prime()) for n in data]
        assert live == [trial(n) for n in data]
        mask = sum(1 << i for i, ok in enumerate(live) if ok)
        shared = len(set(data) & saved_values)
        hits = (mask & pattern).bit_count()
        assert hits >= threshold
        rows.append((hits, mask.bit_count(), (mask & LINE[6]).bit_count(), shared, a, k))
    print("Histogram by matches", sorted(Counter(r[0] for r in rows).items()))
    print("Overlap, primes, central, reused original primes, a, k")
    print("Leaders", sorted(rows, reverse=True)[:10])
    print("Center counts", sorted(Counter(r[2] for r in rows).items()))
    print("Centers removed by wheel", sorted(Counter(gcd(r[-2]+6, STEP) for r in rows).items()))
    digest = sha256()
    for k, a, score in sorted((r[-1], r[-2], r[0]) for r in rows):
        digest.update(f"{k},{a},{score}\n".encode())
    print("Digest", digest.hexdigest())
    if pattern == SAVED:
        assert digest.hexdigest() == "8a4321b3d04bedb7c27168fcadcafb4ff3793e331720568a0d03022d54e0635e"
        assert sorted(r[-2:] for r in rows if r[0] == 27) == list(LEADERS)
        assert (35, 35, 13, 35, FIRST, 1) in rows
        assert any(r[:3] == (24, 36, 10) and r[-2:] == (46_878_277, 501) for r in rows)
        print("Same step", [r for r in rows if r[-1] == 1])
        print("With reused primes", [r for r in rows if r[3]])
        row_check(rows)
    else:
        assert digest.hexdigest() == "63a6eee8663932ab7c5e6dbd0c8a3717a33d0433e4ca00f7b631564caf17c225"
        side_report(rows)
    return rows


def common_marks():
    masks = [sum(1 << i for i, n in enumerate(pixels(a, k)) if trial(n)) for a, k in LEADERS]
    x, y, z = masks
    shared = x & y & z
    assert marks(SAVED & ~(x | y | z)) == [(12, 0)]
    assert marks(shared & ~SAVED) == [(6, -2)]
    assert (shared & SAVED).bit_count() == 18
    majority = (x & y) | (x & z) | (y & z)
    assert marks(CENTER & ~majority) == [(12, 0)]
    for r, c in ((12, 0), (6, -2)):
        for a, k in ((FIRST, 1), *LEADERS):
            n = a+(r-1)*k*STEP+c+6
            print("Row, offset, number, least prime divisor", r, c, n,
                  next((p for p in PRIMES if n % p == 0), n))
    return masks


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all comparisons")
    common_marks()
    with TemporaryDirectory() as folder:
        target = Path(folder)/"scan"
        source = Path(__file__).with_suffix(".cpp")
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", str(source), "-o", target], check=True)
        for pattern, threshold in ((SAVED, 24), (SIDE, 18)):
            report(census(target, pattern, threshold), pattern, threshold)
