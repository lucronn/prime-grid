"""Replay all composite shapes, compare two enlarged prime censuses, and certify minimality."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import factorial, gcd, prod
from pathlib import Path
from sys import argv

from flint import fmpz
from gmpy2 import is_prime

import prime_thirteen_exchanges as ideal
import prime_thirteen_exchanges_check as independent
from prime_thirteen_directions import FIRST, STEP, windows
from prime_thirteen_exchanges_four import (
    DENOMINATORS, exchanges, fifth_change, instantiate, pair_exchanges, placements,
    small_obstructions, valid,
)
from prime_thirteen_exchanges_grid import check_hit, norm_reference, split_profiles
from prime_thirteen_exchanges_original import independent_swaps
from prime_thirteen_exchanges_replay import records, reflected
from structure import primes_through


HIGH = 1 << 32


def powers(n):
    return [(int(p), int(e)) for p,e in fmpz(n).factor()]


def profile_count(L):
    count = 1
    for i, (p, e) in enumerate(powers(L)):
        base = split_profiles(p)
        if not i or e > 1:
            assert all(len(set(r)) == 6 for r in base)
        options = len(base)
        if i:
            options = sum(720//prod(factorial(x) for x in Counter(r).values()) for r in base)
        count *= options*p**(2*e-2)
    return count


def check_shapes(earlier, composite, costs):
    small_obstructions()
    prior = records(earlier,0)
    trial = records(composite,0)
    assert len(prior) == 4590
    assert trial & prior == {s for p in DENOMINATORS for s in exchanges(p)}
    new = trial-prior
    requested = {l for l in range(7,1490) if gcd(l,30) == 1 and not fmpz(l).is_prime()}
    for p in primes_through(1489):
        if p < 7:
            continue
        q = p*p
        while q//gcd(q,STEP) <= 1489:
            requested.add(q)
            q *= p
    rows = {}
    for line in Path(costs).read_text().splitlines()[1:]:
        if not line[:1].isdigit():
            break
        l, *row = map(int,line.split())
        assert l not in rows and row[0] == profile_count(l)
        rows[l] = row
    assert set(rows) == requested | {p for p in DENOMINATORS if p >= 7}
    frequency = Counter(s[0] for s in trial)
    assert all(row[-1] == frequency[l] for l,row in rows.items())
    for label, group in (("Composite",requested),("All runs",set(rows))):
        print(label, "L, nonempty profiles, nonempty hits, totals",
              len(group),sum(bool(rows[l][0]) for l in group),sum(bool(rows[l][-1]) for l in group),
              [sum(rows[l][i] for l in group) for i in range(5)])
    tested = requested | set(primes_through(1489))
    shapes = prior | trial
    assert all(s[0] in tested and valid(s) for s in shapes)
    four = {s for s in shapes if fifth_change(s)}
    assert shapes-four == {s for l in tested for s in reflected(l)}
    assert four == set(placements()) == set(pair_exchanges())
    print("New, union, through 1489, four only",len(new),len(shapes),
          sum(s[0] <= 1489 for s in shapes),len(four))
    print("Beyond 1489",sorted(Counter(s[0] for s in shapes if s[0] > 1489).items()))
    return tested, shapes


def windows_replay(tested, shapes):
    index = defaultdict(list)
    for shape in shapes:
        index[shape[0]].append(shape)
    original = {}
    hits = set()
    full = 0
    lines = list(windows())
    assert len(lines) == 596
    for first, step in lines:
        factors = [tuple(p**i for i in range(e+1)) for p,e in powers(step) if split_profiles(p)]
        denominators = {prod(parts) for parts in product(*factors)} - {1}
        full += denominators <= tested
        if (first,step) == (FIRST,STEP):
            assert denominators <= tested
        for l in denominators & tested:
            for shape in index[l]:
                _,new = instantiate(first,step,shape)
                score = sum(n >= 2 and bool(is_prime(n)) for n in new)
                if (first,step) == (FIRST,STEP):
                    assert new not in original
                    original[new] = (shape,score)
                if score == 6:
                    hit = (first,step,*shape)
                    check_hit(hit)
                    hits.add(hit)
    assert hits == {hit for hit in norm_reference(lines) if hit[2] in tested}
    print("Fully covered windows, successes",full,len(hits),sorted(Counter(h[2] for h in hits).items()))
    assert set(independent_swaps()) == {n for n,(s,_) in original.items() if not fifth_change(s)}
    print("Original, denominator, prime counts",len(original),
          sorted(Counter(s[0] for s,_ in original.values()).items()),
          sorted(Counter(score for _,score in original.values()).items()))
    assert len(original) == 122
    assert [n for n,(_,score) in original.items() if score >= 5] == [
        (15002263,15010843,15135253,15148123,15216763,15229633)]
    assert 15135253 == 7*17*193*659
    for n,(s,score) in sorted(original.items()):
        if fifth_change(s):
            assert sum(x > 7 and x%7 == 0 for x in n) == 1


def extended(first,second):
    """Generate the ten placements from the independent rational pair equation."""
    assert Path(first).read_bytes() == Path(second).read_bytes()
    panel = [tuple(map(int,line.split())) for line in Path(second).read_text().splitlines()]
    assert panel == sorted(set(panel))
    placements_by_pairs = pair_exchanges()
    assert len(placements_by_pairs) == 10
    winners = []
    counts = Counter()
    for a,d in panel:
        assert a+12*d <= HIGH and d % 49 == 0
        for shape in placements_by_pairs:
            _,new = instantiate(a,d,shape)
            score = sum(bool(is_prime(n)) for n in new)
            counts[score] += 1
            if score == 6:
                check_hit((a,d,*shape))
                winners.append((a+12*d,a,d,shape))
    print("Independent lines, candidates, winners",len(panel),sorted(counts.items()),sorted(winners))
    assert len(panel) == 1444 and len(winners) == 2
    assert all(d % 210210 == 0 for a,d in panel)
    max_l = max(prod(p**e for p,e in powers(d) if p%5 == 1) for _,d in panel)
    print("Largest possible five-entry denominator across the panel",max_l)
    assert max_l == 16291
    for _,a,d,shape in sorted(winners):
        unit = d//7
        assert d % 7 == 0
        bound = prod(p**e for p,e in powers(d) if p%5 == 1)
        print("First, step, unit, maximum L for five",a,d,unit,bound)
        assert bound <= 16387


def five():
    primes = primes_through(1500)
    rows = [r for r,_ in independent.shapes(5)]
    # A regular step divisible by 49 contains the factor 2*3*5*49*13
    # coprime to the reduced denominator for five entries.
    assert not independent.sieve(rows, HIGH//(12*19110), 349)
    for limit in (HIGH//(12*210), HIGH//(12*2730), 16387):
        certificates = []
        for a in ideal.shapes(5):
            cap = ideal.gap_limit(a)*limit**6
            divisor = 1
            for p in primes:
                if not ideal.split_shifts(a,p):
                    divisor *= p
                if 4*divisor > cap:
                    break
            certificates.append((Fraction(4*divisor,cap),a,p))
        least = min(certificates)
        print("Five, L limit, survivors, least ratio, rows, last prime",
              limit, sum(x[0] <= 1 for x in certificates),float(least[0]),least[1],
              max(x[2] for x in certificates))
        if least[0] > 1:
            assert len(rows) == len(certificates) == 255
            assert not independent.sieve(rows,limit,1500)
            return
    raise AssertionError("Five-entry bound failed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    tested, shapes = check_shapes(*argv[1:4])
    windows_replay(tested,shapes)
    extended(*argv[4:])
    five()
