"""Exact phase pilot and conditional budget for deep quartic screening."""

from collections import defaultdict
from decimal import Decimal as D, localcontext
from math import ceil
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run

from flint import fmpz

import prime_norm_window_wheel_quarticmix as m
from prime_norm_window_wheel_quarticprice import EULER, START, END, VS, YEAR, high_sign


BANDS = (42, 48, 54, 58)
LENGTH = END-START
SURVIVORS = 10909730
MAXIMUM = 4*(END-1)+1


def prime_sample():
    rng = Random(20261220359)
    for k in (18,)+BANDS:
        primes = set()
        while len(primes) < (8 if k == 18 else 4):
            p = rng.randrange(2**(k-1)+1, 2**k, 2)
            if p not in primes and fmpz(p).is_prime():
                primes.add(p)
                yield p


def direct_flags(p):
    # Independently solve the original polynomial for v via modular division.
    hits = []
    for j in range(65536):
        a = START+j
        x = pow(2, a, p)
        square = x*x%p
        offset = -(square+pow(square, -1, p))
        for t in (1, -1):
            v = (offset-t*x+63)%p-63
            if v <= 63 and v in VS and t == high_sign(v, a%2):
                assert (x**4+t*x**3+v*x*x+1)%p == 0
                hits.append((j << 7)+(v+63))
    return hits


def positive_controls():
    blocks = []
    for a in range(11, 15):
        x = 1 << a
        for v in VS:
            t = high_sign(v, a%2)
            p = x**4+t*x**3+v*x*x+1
            if fmpz(p).is_prime():
                for lane in range(a%2, 16, 2):
                    blocks.append((p, p-1+a-lane, lane, v))
    assert len(blocks) == 72
    blocks.append((16139, 984, 1, -53))
    executable = Path("/tmp") / Path(__file__).stem
    requests = "".join(f"{p} {a}\n" for p, a, _, _ in blocks)
    result = run([str(executable)], input=requests, capture_output=True, text=True,
                 timeout=5, check=True)
    coverage = set()
    for block, line in zip(blocks, result.stdout.splitlines(), strict=True):
        p, start, lane, v = block
        modulus, _, _, _, _, _, strict, count, *hits = map(int, line.split())
        assert modulus == p and len(hits) == count
        assert ((lane << 7)+v+63) in hits
        truth = []
        for j in range(16):
            x = pow(2, start+j, p)
            for w in VS:
                t = high_sign(w, j%2)
                if (x**4+t*x**3+w*x*x+1)%p == 0:
                    truth.append((j << 7)+w+63)
        assert sorted(hits) == sorted(truth)
        if p == 16139:
            assert strict == 1
        else:
            coverage.add((lane, high_sign(v, lane%2)))
    assert len(coverage) == 32
    print("constructed high hits, lane/sign pairs, strict control", 72, len(coverage), strict)


def pilot():
    primes = list(prime_sample())
    executable = Path("/tmp") / Path(__file__).stem
    result = run([str(executable)], input="".join(f"{p} {START}\n" for p in primes),
                 capture_output=True, text=True, timeout=12, check=True)
    trials = defaultdict(list)
    lanes = set()
    signs = set()
    for line in result.stdout.splitlines():
        p, trial, base, test, kept, wrong, boundary, count, *hits = map(int, line.split())
        assert len(hits) == count
        k = p.bit_length()
        if k == 18:
            assert direct_flags(p) == hits
            lanes.update((item >> 7)%16 for item in hits)
            signs.update(high_sign((item & 127)-63, (item >> 7)%2) for item in hits)
        else:
            for hit in hits:
                a, v = START+(hit >> 7), (hit & 127)-63
                x = pow(2, a, p)
                t = high_sign(v, a%2)
                assert v in VS and (x**4+t*x**3+v*x*x+1)%p == 0
        assert trial == len(trials[p])
        trials[p].append((base, test, kept, count, wrong, boundary))
    assert set(trials) == set(primes)
    small = [rows[0] for p, rows in trials.items() if p.bit_length() == 18]
    print("short: retained, hits, wrong orientation misses, strict misses",
          *(sum(col) for col in list(zip(*small))[2:]))
    print("lanes and signs", sorted(lanes), sorted(signs))
    assert len(lanes) == 16 and len(signs) == 2
    print("high: bits, scalar and window ns, pct saved, speed, wins, retained, strikes")
    upper = 0
    for k in BANDS:
        rows = [r for p, group in trials.items() if p.bit_length() == k for r in group]
        assert len(rows) == 12
        base, test, kept, hits, _, _ = zip(*rows)
        before, after = median(base)/LENGTH, median(test)/LENGTH
        print(k, f"{before:.6f}", f"{after:.6f}", round(100*(1-after/before), 4),
              round(before/after, 6), sum(a > b for a, b in zip(base, test)),
              f"{sum(kept)/(12*LENGTH):.8f}", sum(hits)//3)
        print("window min,max, median paired ratio",
              min(test)/LENGTH, max(test)/LENGTH, median(a/b for a, b in zip(base, test)))
        upper = max(upper, max(test)/LENGTH)
    return D(ceil(10*upper))/10


def supply(k):
    mean = D(".9")*SURVIVORS*17/k
    rate = k*EULER/MAXIMUM
    debit = D(".003002")+D(2)**78*D(-80).exp()
    needed = ceil((D(".5")-debit).ln()/(1-rate).ln())
    assert 1-(1-rate)**(needed-1)-debit < D(".5") <= 1-(1-rate)**needed-debit
    gap = mean-needed+1
    assert gap > 0
    loss = 100*mean/(100*mean+gap*gap)
    assert loss <= D(".001")
    limit = gap*gap/(999*mean)
    # With Var<=100*mean the .001 shortage bound needs (mean-needed+1)^2>=99900*mean.
    minimum = ((D(99900).sqrt()+D(99900+4*(needed-1)).sqrt())/2)**2
    fraction = minimum*k/(17*SURVIVORS)
    half = 1-(1-rate/2)**int(mean)-debit
    if k in (40, 48, 52, 55, 58):
        print("supply k, mean, needed, loss, max variance ratio, min thinning ratio, half-rate",
              k, round(mean, 1), needed, round(loss, 9), round(limit, 2),
              round(fraction, 6), round(half, 6))
    return needed


def publication(k, ns):
    bound = 2**k
    # Dusart's upper bound applies throughout this range.
    primes = ceil(bound/(D(bound).ln()-D("1.1")))
    return (D(bound)*5+primes*(D(10000)+ns*LENGTH))/10**9


def pricing(observed):
    print("upper observed ns rounded", observed)
    raw = LENGTH*len(VS)
    setup = D(2001)+D(raw)/1000+D(4**17)/4_000_000+75*86400
    read = D(3*2**20)/m.RATE
    paths = {k: supply(k) for k in range(40, 59)}
    step_count = MAXIMUM-2
    for normalizer in (None, 33, 24):
        primary = m.seconds(m.SHORT, False)
        replay = m.seconds(102*m.UNIT, False)
        if normalizer:
            primary *= D(21)/normalizer
            replay *= D(33)/normalizer
        primary += read
        fixed = setup+read+1+D(".090")+step_count*replay
        print("model, primary ms", normalizer, round(1000*primary, 7))
        for price in sorted({D(i) for i in (1, 5, 10, 100)} | {observed}):
            rows = []
            for k, count in paths.items():
                extra = fixed+D(8*(raw+count))/m.RATE+D("1.060")*count
                cpu = publication(k, price)
                gpu = step_count*count*primary
                required = (138000*YEAR-extra-cpu)/(step_count*count)
                rows.append(((extra+cpu+gpu)/YEAR, k, cpu/YEAR, gpu/YEAR,
                             required*1000, (extra+max(cpu, gpu))/YEAR))
            if price == observed:
                matched = rows[51-40][0]
                old = matched+(publication(51, D("2.5"))-publication(51, observed))/YEAR
                print("matched TF51, 2.5 vs rounded ns, pct, speedup",
                      *(round(x, 6) for x in (old, matched, 100*(1-matched/old), old/matched)))
            best = min(rows)
            overlap = min(rows, key=lambda r: r[5])
            required = max(rows, key=lambda r: r[4])
            print("ns, best k, years, CPU, GPU, perfect overlap k/years, max allowed k/ms",
                  price, best[1], round(best[0], 2), round(best[2], 2), round(best[3], 2),
                  overlap[1], round(overlap[5], 2), required[1], round(required[4], 7))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        positive_controls()
        pricing(pilot())

