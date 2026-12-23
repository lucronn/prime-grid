"""Recheck the centered-window shuffle by direct segmented sieving.

Run in the directory of prime_thirteen.csv, with prime_thirteen_density.py
next to this file. The independent calculation compares every block count,
eligible side set, observed count, mean and marginal upper tail.
"""
import csv
from bisect import bisect_left
from collections import Counter, defaultdict
from math import isqrt

import prime_thirteen_density as model

def sieve():
    limit = 536_838_145
    primes = [p for p in range(3, isqrt(limit)+1, 2) if all(p%q for q in range(3, isqrt(p)+1, 2))]
    fixed, windows = set(), []
    with open('prime_thirteen.csv') as source:
        for length, first, step, last in list(csv.reader(source))[1:]:
            terms = list(range(int(first), int(last)+1, int(step)))
            assert len(terms) == int(length)
            fixed.update(terms)
            windows.extend(terms[i:i+13] for i in range(len(terms)-12))

    pools = model.dyadic_pools(fixed, [(line[0], line[1]-line[0]) for line in windows])
    values = sorted({t+x for line in windows for t in line for x in (-6,-4,-2,0,2,4,6)})
    eligible, prime = set(), set()
    assert 4096 < min(values) < max(values) <= limit

    for k in range(12, 29):
        bottom = 2**k
        top = min(2**(k+1)-1, limit)
        choices = successes = 0
        for lo in range(bottom+1, top+1, 2**21):
            size = min(2**20, (top-lo)//2+1)
            live = bytearray([1])*size
            start = bisect_left(values, lo)
            stop = bisect_left(values, lo+2*size)
            region = values[start:stop]
            for p in primes:
                if p > 719 and p*p >= lo+2*size:
                    break
                i = ((p-lo)//2) % p
                if i < size:
                    live[i::p] = bytes((size-1-i)//p+1)
                if p == 719:
                    choices += live.count(1)
                    eligible.update(n for n in region if live[(n-lo)//2])
            successes += live.count(1)
            prime.update(n for n in region if live[(n-lo)//2])
        known = len({n for n in fixed if bottom <= n <= top})
        assert (successes-known, choices-known) == pools[k]
    assert fixed <= prime <= eligible
    print('Direct sieve agrees in all 17 blocks')
    return fixed, windows, pools, eligible, prime


def recurrence(sites, known, pools):
    law = [1.]
    for k, take in Counter(n.bit_length()-1 for n in sites).items():
        wins, total = pools[k]
        block = [1.]
        for j in range(take):
            next_block = [0.]*(len(block)+1)
            for n, mass in enumerate(block):
                next_block[n] += mass * (total-wins-j+n)/(total-j)
                next_block[n+1] += mass * (wins-n)/(total-j)
            block = next_block
        combined = [0.]*(len(law)+take)
        for i, old in enumerate(law):
            for j, mass in enumerate(block):
                combined[i+j] += old*mass
        law = combined
    return 13+known+sum(i*p for i,p in enumerate(law)), sum(law[22-known:])

def draw_block(k, rows, sites, wins, size):
    law = {(0, (0,)*len(rows)): 1.}
    for t, n in enumerate(n for n in sites if n.bit_length()-1 == k):
        updated = defaultdict(float)
        for (found, scores), mass in law.items():
            p = (wins-found)/(size-t)
            if p > 0:
                hits = tuple(score+(n in row[0]) for score, row in zip(scores, rows))
                updated[found+1, hits] += mass*p
            if p < 1:
                updated[found, scores] += mass*(1-p)
        law = updated
    assert abs(sum(law.values())-1) < 1e-12
    return law


def direct(group, windows, pools, used, high):
    rows = [windows[a] for a in group]
    sites = set.union(*(s for s, n in rows))
    law = {tuple(n for s, n in rows): 1.}
    for k in {n.bit_length()-1 for n in sites}:
        wins, size = pools[k]
        size -= used[k]
        wins = min(size, wins) if high else max(0, wins-used[k])
        inner = draw_block(k, rows, sites, wins, size)
        updated = defaultdict(float)
        for old, p1 in law.items():
            for (total, term), p2 in inner.items():
                updated[tuple(x+y for x, y in zip(old, term))] += p1*p2
        law = updated
    assert abs(sum(law.values())-1) < 1e-12
    result = sum(v for x, v in law.items() if max(x) >= 22)
    active = model.remaining(pools, used, upper=high)
    known = [k for _, k in rows]
    sets = [s for s, _ in rows]
    exact = model.group_hit(list(range(len(rows))), sets, known, active)
    assert abs(result-float(exact)) < 1e-13
    return result


def main():
    fixed, windows, pools, eligible, prime = sieve()
    active = {}
    for line in windows:
        side = {n for t in line for n in range(t-6, t+7)} - set(line)
        known = len(side & fixed)
        sites = (side & eligible)-fixed
        assert sites == {n for n in side-fixed if model.survives(n)}
        assert side & prime == {n for n in sites if model.is_prime(n)} | (side & fixed)
        mean, tail = recurrence(sites, known, pools)
        exact_mean, exact_tail = model.distribution(sites, known, pools)
        assert abs(mean-float(exact_mean)) < 1e-12 and abs(tail-float(exact_tail)) < 1e-14
        if tail > 0:
            assert line[0] not in active
            active[line[0]] = (sites, known)
    print('All 596 eligibility sets, prime labels, expectations and upper tails agree')
    assert len(active) == 24
    seen = set()
    parts = []
    for a, (sites, certain) in active.items():
        if a in seen:
            continue
        group = [b for b, (other, k) in active.items() if sites & other]
        assert len(group) <= 2 and not seen.intersection(group)
        seen.update(group)
        parts.append(group)
    assert len(parts) == 20
    for reverse in (True, False):
        ordered = sorted(parts, key=lambda g: direct(g, active, pools, Counter(), True), reverse=reverse)
        used = Counter()
        low = high = 1.
        for g in ordered:
            low *= 1-direct(g, active, pools, used, False)
            high *= 1-direct(g, active, pools, used, True)
            used.update(n.bit_length()-1 for n in set.union(*(active[a][0] for a in g)))
        print('Descending' if reverse else 'Ascending', 1-low, 1-high)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable checks')
    main()
