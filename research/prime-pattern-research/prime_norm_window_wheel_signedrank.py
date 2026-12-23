"""Frozen signed-row ranking test. See prime_norm_window_wheel_signedrank.md."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, exp, log, sqrt
from pathlib import Path
from random import Random
from subprocess import run
from time import process_time

from flint import fmpz

from prime_norm_window_wheel_narrowfold import primes_to


START = 166_096_404
PROFILE = 12*1024
SAMPLE = 256
PANELS = {64: range(3, 226, 6), 192: range(-231, -454, -6)}
EXECUTABLE = Path("/tmp") / Path(__file__).stem
RATE = 17*exp(.5772156649015329)


def eligible(r, u):
    if u == 123:
        return r % 5 != 0
    if u in (-291, -363):
        return r % 2 != 0
    return True


def read_flags():
    raw = run([EXECUTABLE], check=True, stdout=-1).stdout
    step = PROFILE+SAMPLE
    assert len(raw) == 76*step and set(raw) == {0, 17, 19}
    profile, sample = {}, {}
    for i, u in enumerate((*PANELS[64], *PANELS[192])):
        base = i*step
        profile[u] = raw[base:base+PROFILE]
        sample[u] = raw[base+PROFILE:base+step]
        assert 19 not in profile[u]
    return profile, sample


def verify_flags(profile, sample):
    # Independent modular powers at large r, direct primorial gcd at small r.
    primes = primes_to(2**17)
    common = fmpz.primorial_ui(2**17)
    extra = fmpz.primorial_ui(2**19)//common
    checks = Counter()
    for start, multipliers in PANELS.items():
        for u in multipliers:
            for j in (abs(u)*17 % PROFILE, PROFILE-1):
                r = START+j
                for p in primes:
                    x = pow(2, r, p)
                    if (x*x+u*x+1) % p == 0:
                        break
                else:
                    p = None
                assert (p is None) == (profile[u][j] == 0)
                checks["profile"] += 1
            for r in range(start, start+128):
                n = fmpz((1 << (2*r))+(u << r)+1)
                mark = 0
                if common.gcd(n) != 1:
                    mark = 17
                elif extra.gcd(n) != 1:
                    mark = 19
                assert mark == sample[u][r-64]
                checks["sample"] += 1
    print("independent flag checks", dict(checks))


def profiles(flags):
    scores = {}
    for u, row in flags.items():
        for phase in range(12):
            first = (phase-START) % 12
            group = row[first::12]
            if u in (123, -291, -363):
                group = bytes(v for j, v in enumerate(group)
                              if eligible(START+first+12*j, u))
            if group:
                scores[u, phase] = Fraction(group.count(0), len(group))
    print("profile classes, min, max", len(scores), min(scores.values()), max(scores.values()))
    return scores


def select(start, flags, scores):
    rng = Random(332000+start)
    rows = []
    total = eligible_count = 0
    rank_cost = deep_cost = 0
    for r in range(start, start+128):
        raw = [u for u in PANELS[start] if eligible(r, u)]
        eligible_count += len(raw)
        keys = {u: rng.random() for u in raw if flags[u][r-64] != 17}
        h = (total+len(keys))//4-total//4
        total += len(keys)
        before = process_time()
        ranking = sorted(keys, key=lambda u: (-scores[u, r % 12], keys[u]))
        ranked = set(ranking[:h])
        rank_cost += process_time()-before
        before = process_time()
        deeper = {u for u in keys if not flags[u][r-64]}
        control = set(sorted(deeper, key=keys.get)[:h])
        deep_cost += process_time()-before
        rows.append((r, set(keys), ranked, control, deeper))
    assert sum(len(row[2]) for row in rows) == total//4
    print("start, raw, eligible, screened, slots", start, 128*len(PANELS[start]),
          eligible_count, total, total//4)
    print("selection cpu rank, control", rank_cost, deep_cost)
    return rows


def prove(panel):
    labels = []
    for base in (3, 6):
        before = process_time()
        results = []
        for r, pool, *_ in panel:
            hits = set()
            for u in sorted(pool):
                n = (1 << (2*r))+(u << r)+1
                assert n % 24 == 17 and u*u < (1 << r)
                modulus = n if base == 3 else fmpz(n)
                if pow(base if base == 3 else fmpz(base), (n-1)//2, modulus) == n-1:
                    hits.add(u)
            results.append(hits)
        print("base, cpu", base, process_time()-before)
        labels.append(results)
    assert labels[0] == labels[1]
    return labels[0]


def weights(m, p, h):
    return [comb(p, j)*comb(m-p, h-j) for j in range(min(p, h)+1)]


def check_null():
    for m in range(9):
        for p in range(m+1):
            for h in range(m+1):
                oracle = Counter(sum(i < p for i in group)
                                 for group in combinations(range(m), h))
                assert weights(m, p, h) == [oracle[i] for i in range(min(p, h)+1)]


def convolve(strata):
    poly, denominator = [1], 1
    for m, p, h in strata:
        terms = weights(m, p, h)
        updated = [0]*(len(poly)+len(terms)-1)
        for i, a in enumerate(poly):
            for j, b in enumerate(terms):
                updated[i+j] += a*b
        poly = updated
        denominator *= comb(m, h)
    assert sum(poly) == denominator
    return poly


def interval(poly, hits, expected):
    active = [(j, log(w)) for j, w in enumerate(poly) if w]

    def invert(lower):
        left, right = -80., 80.
        for _ in range(65):
            t = (left+right)/2
            logs = [(j, a+t*j) for j, a in active]
            top = max(a for j, a in logs)
            mass = [(j, exp(a-top)) for j, a in logs]
            norm = sum(w for j, w in mass)
            if lower:
                below = sum(w for j, w in mass if j >= hits) < .025*norm
            else:
                below = sum(w for j, w in mass if j <= hits) > .025*norm
            if below:
                left = t
            else:
                right = t
        return sum(j*w for j, w in mass)/norm/expected

    return invert(True), invert(False)


def evaluate(panel, labels, index):
    strata = [(len(row[1]), len(primes), len(row[index]))
              for row, primes in zip(panel, labels)]
    hits = sum(len(row[index] & primes) for row, primes in zip(panel, labels))
    slots = sum(h for m, p, h in strata)
    total_primes = sum(map(len, labels))
    expectation = sum(Fraction(p*h, m) for m, p, h in strata if m)
    poly = convolve(strata)
    assert sum(i*w for i, w in enumerate(poly)) == expectation*sum(poly)
    tail = sum(poly[hits:])/sum(poly)
    lift = hits/float(expectation)
    print("method, slots, hits, missing primes, yield, recall", index, slots, hits,
          total_primes-hits, hits/slots, hits/total_primes)
    print("  expected, lift, tail", float(expectation), lift, tail)
    if index == 2:
        print("  tilted 95% lift", interval(poly, hits, float(expectation)))
    return hits/slots, lift, tail


def contributions(panel, labels, drop=None):
    for row, primes in zip(panel, labels):
        pool = row[1]-{drop}
        selected = row[2]-{drop}
        hits = len(primes & selected)
        expected = len(primes & pool)*len(selected)/len(pool) if pool else 0.
        yield hits, expected


def sensitivity(panel, labels):
    start = panel[0][0]
    ratios = []
    for u in PANELS[start]:
        hits, expected = zip(*contributions(panel, labels, u))
        ratios.append((sum(hits)/sum(expected), u))
    print("delete one multiplier extremes", min(ratios), max(ratios))
    data = list(contributions(panel, labels))
    blocks = []
    for i in range(0, len(data), 16):
        hits, expected = zip(*data[i:i+16])
        blocks.append((sum(hits), sum(expected)))
    rng = Random(332500+start)
    lifts = []
    for _ in range(4096):
        draw = rng.choices(blocks, k=len(blocks))
        hits, expected = zip(*draw)
        if sum(expected):
            lifts.append(sum(hits)/sum(expected))
    lifts.sort()
    print("block replicates, central 95%", len(lifts), lifts[len(lifts)//40],
          lifts[-1-len(lifts)//40])


def assess(panel):
    labels = prove(panel)
    before = process_time()
    observed = sum(map(len, labels))
    pairs = sum(comb(len(p), 2) for p in labels)
    expected = sum(len(row[1])*RATE/(2*row[0]+1) for row in panel)
    extra = sum(comb(len(row[1]), 2)*(RATE/(2*row[0]+1))**2 for row in panel)
    variance = sum(len(row[1])*(RATE/(2*row[0]+1))*(1-RATE/(2*row[0]+1))
                   for row in panel)
    assert all(primes <= row[4] for row, primes in zip(panel, labels))
    print("primes, expected, independent SD, ratio, pairs, expected pairs",
          observed, expected, sqrt(variance), observed/expected, pairs, extra)
    rate, lift, tail = evaluate(panel, labels, 2)
    benchmark, _, _ = evaluate(panel, labels, 3)
    evaluate(panel, labels, 4)
    sensitivity(panel, labels)
    print("analysis cpu", process_time()-before)
    return lift >= 1.25 and rate > benchmark and tail <= .025


if __name__ == "__main__":
    check_null()
    profile, sample = read_flags()
    clock = process_time()
    verify_flags(profile, sample)
    print("independent checks cpu", process_time()-clock)
    clock = process_time()
    score = profiles(profile)
    print("profile processing cpu", process_time()-clock)
    panels = [select(start, sample, score) for start in PANELS]
    passed = [assess(panel) for panel in panels]
    print("passes", passed, "replicated", all(passed))
