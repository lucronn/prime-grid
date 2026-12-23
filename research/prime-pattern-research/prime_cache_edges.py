"""Point counts, sparse matching and unpaired modular-list recovery."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt

from prime_cache_period import H, primes_through
from prime_cache_rank import binary_rank


K = H//2
SIZE = 2**23
D = 164_585_019


def arctan(q):
    n = 34
    partial = sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(n))
    return partial, partial+F(1, (2*n+1)*q**(2*n+1))


def mean(primes):
    scale = 1 << 96
    lo = hi = scale
    for p in primes[2:]:
        factor = p-1 if p % 3 == 1 else p+1
        lo = lo*factor//p
        hi = (hi*factor+p-1)//p
    a, b = arctan(5)
    c, d = arctan(239)
    pi_lo, pi_hi = 16*a-4*d, 16*b-4*c
    sqrt_lo = isqrt(3*scale**2)
    err = F(1, 2**80)
    return (1-err)*lo*pi_lo/(2*(sqrt_lo+1)), (1+err)*hi*pi_hi/(2*sqrt_lo)


def prices():
    primes = primes_through(2**20)
    lo, hi = mean(primes)
    print("per slot, floor and ceil scaled by 10^19",
          int(10**19*lo), int(10**19*hi)+1)
    print("expected edges", float(SIZE*lo), float(SIZE*hi))
    assert len(primes_through(255)) == 54 and H < 2**29-1
    divisor_log = H//8+54*29
    repeats_log = 47+divisor_log+(K-D+3)-(K+450)
    print("expected ordered repeat upper exponent", repeats_log)
    assert repeats_log < -120_000_000
    # Rosser-Schoenfeld interval bound. Integers tried are uniform odd.
    pool = 2**126*(F(2, 127)/F(".69315")-F("1.25506")/126/F(".69314"))
    assert pool > 2**119 and F(63, 64)**4096 < F(1, 2**90)
    assert F(H, 126) < 2**22
    print("log lower false pairs each direction, unit version",
          2*K-12-(K-457)-2*127, 2*K-13-(K-457)-127)
    for logcap in (28, 29, 30, 32):
        cap = 1 << logcap
        cutoff = hi*SIZE/cap
        bad = hi*SIZE*cap*SIZE*F(2**22, 2**119)
        discovery = F(".53280652")-cutoff-bad-F(1, 2**89)
        print("cap log, cap loss, all triples, floor, packed GiB, queries, stress queries/s",
              logcap, float(cutoff), float(bad), float(discovery), 32*cap/2**30,
              SIZE*cap, round(SIZE*cap/17_026_668, 1))
    print("expected complement probes, stress rate",
          int(hi*SIZE**2)+1, float(hi*SIZE**2/17_026_668))


def actual_points(labels):
    out = []
    for index, label in enumerate(labels):
        for y in range(1, isqrt(label//3)+1, 2):
            x = isqrt((label-3*y*y)//4)
            if x % 2 and 4*x*x+3*y*y == label:
                out.append((index, x, y))
    return out


def recover(labels, left, right, prime, sign=1):
    counts = Counter(right)
    return tuple(sum(counts[(n-sign*u) % prime] for u in left) % 2 for n in labels)


def controls():
    trials = edges = collisions = misses = false_pos = wrong = lost = 0
    unpaired = dedup = repeated_labels = span_checks = 0
    for k in (9, 10, 11):
        xbound = 1 << (2*k)
        for m, residue in ((192, 31), (960, 607)):
            start = (3*xbound//4+m-1)//m*m+residue
            end = 7*xbound//8
            points = {}
            for x in range(1, isqrt(end//4)+1, 2):
                for y in range(1, isqrt((end-4*x*x)//3)+1, 2):
                    index, rem = divmod(4*x*x+3*y*y-start, m)
                    if not rem and index >= 0:
                        points.setdefault(index, set()).add((x, y))
            for steps in ((1, 4, 13), (1, 3, 7)):
                shifts = sorted(sum(b*u for b, u in zip(tag, steps))
                                for tag in product((0, 1), repeat=3))
                assert len(set(shifts)) == 8
                masks = []
                for a in range(min(48, (end-start)//m-shifts[-1])):
                    labels = [start+m*(a+delta) for delta in shifts]
                    found = actual_points(labels)
                    direct = {(j, x, y) for j, delta in enumerate(shifts)
                              for x, y in points.get(a+delta, ())}
                    assert set(found) == direct
                    xs = Counter(x for j, x, y in found)
                    ys = Counter(y for j, x, y in found)
                    rows = [sum(1 << y for j, xx, y in found if xx == x) for x in xs]
                    rank = binary_rank(rows)
                    pairs = sum(v*(v-1) for v in (*xs.values(), *ys.values()))
                    assert len(found)-pairs <= rank <= len(found)
                    if not pairs:
                        assert rank == len(found)
                    else:
                        collisions += 1
                    masks.append(sum(1 << (a+d) for d in shifts if points.get(a+d)))
                    values = Counter(j for j, _, _ in found)
                    repeated_labels += any(v >= 2 for v in values.values())
                    exact = tuple(values[i] % 2 for i in range(8))
                    for p in (17, 107, 2**31-1):
                        # Only the vertex sets, with each distinct coordinate once.
                        left = sorted((4*x*x % p for x in xs), reverse=True)
                        right = sorted(3*y*y % p for y in ys)
                        result = recover(labels, left, right, p)
                        if p > xbound:
                            assert result == exact
                            unpaired += 1
                            wrong += recover(labels, left, right, p, sign=-1) != exact
                            lost += recover(labels, left[1:], right, p) != exact
                            raw = [4*x*x % p for j, x, y in found]
                            dedup += recover(labels, raw, right, p) != exact
                        else:
                            misses += result != exact
                            false_pos += sum(v and not z for v, z in zip(result, exact))
                    trials += 1
                    edges += len(found)
                dim = binary_rank(masks)
                assert sum(bool(row) for row in masks) <= dim*len(shifts)
                assert sum(bool(row >> (a+shifts[-1])) for a, row in enumerate(masks)) <= dim
                span_checks += 1
    assert all((collisions, misses, false_pos, dedup, wrong, lost, repeated_labels))
    print("matrices, edges, coordinate collisions, repeated labels, span panels",
          trials, edges, collisions, repeated_labels, span_checks)
    print("unpaired, small-modulus failures, false ones, wrong sign, lost term, raw duplicates",
          unpaired, misses, false_pos, wrong, lost, dedup)


if __name__ == "__main__":
    prices()
    controls()

