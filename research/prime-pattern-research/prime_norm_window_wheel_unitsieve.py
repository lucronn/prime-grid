"""Matched deterministic Lucas-unit calendars with a direct modular audit."""

from decimal import Decimal as D, localcontext
from math import gcd
from pathlib import Path
from random import Random
from subprocess import run

from prime_norm_window_wheel_exponentfold import BAND, PRICE, R, YEAR
from prime_norm_window_wheel_narrowfold import primes_to
from prime_norm_window_wheel_signedfold import EULER
from prime_norm_window_wheel_unitfold import lucas, unit


END = 166374059
BINS = (END-R+BAND-1)//BAND
KS = [k for k in range(2, 4097, 2) if k % 12 in (2, 10)]
WEIGHTS = [lucas(k).bit_count() for k in KS]
STAGES = (5, 31, 127, 1 << 14, 1 << 15, 1 << 16, 1 << 17)
RAW = (END-R)*len(KS)
SAMPLES = 32768
LOSS = D(".002002")
LINK = D("320e9")
EXECUTABLE = Path("/tmp") / Path(__file__).stem


def direct(exponents, multipliers):
    primes = primes_to(STAGES[-1])
    values = {k: lucas(k) for k in multipliers}
    checks = {}
    for r in exponents:
        residues = [(p, pow(2, r, p)) for p in primes]
        for k, u in values.items():
            first = 1
            if r % 4 and gcd(r, k//2) == 1:
                first = next((p for p, x in residues if (x*x+(u % p)*x+1) % p == 0),
                             STAGES[-1]+1)
            checks[KS.index(k), r-R] = sum(1 << j for j, limit in enumerate(STAGES)
                                             if first > limit)
    return checks


def census():
    rng = Random(20261220349)
    sample = [(rng.randrange(len(KS)), rng.randrange(END-R)) for _ in range(SAMPLES)]
    checks = direct([R, R+1, END-2, END-1]+rng.sample(range(R+2, END-2), 12),
                    [2, 10, 26, 1666, 2990, 4094])
    query = sample+list(checks)
    data = [f"{k} {weight}" for k, weight in zip(KS, WEIGHTS)]
    data += [str(len(query))]+[f"{i} {j}" for i, j in query]
    output = run([str(EXECUTABLE)], input="\n".join(data)+"\n", capture_output=True,
                 text=True, check=True, timeout=15).stdout.splitlines()
    assert len(output) == len(STAGES)*BINS+len(query)
    bins = []
    expected = [(43229722, 43229675, 43228985), (22421922, 32415051, 22421513),
                (13032878, 25135289, 13032567)]
    for s, limit in enumerate(STAGES):
        rows = []
        for j in range(BINS):
            stage, index, *values = map(int, output[s*BINS+j].split())
            assert (s, j) == (stage, index) and len(values) == 4
            assert sum(values[:3]) <= values[3] <= max(WEIGHTS)*sum(values[:3])
            if s:
                assert all(x <= y for x, y in zip(values, bins[-1][j]))
            rows.append(values)
        bins.append(rows)
        totals = tuple(map(sum, zip(*rows)))
        if s < len(expected):
            assert totals[:3] == expected[s]
        print("depth, residues 1/2/3, total, products", limit, totals[:3],
              sum(totals[:3]), totals[3])
    flags = list(map(int, output[len(STAGES)*BINS:]))
    assert flags[SAMPLES:] == list(checks.values())
    assert all(v & (v+1) == 0 and 0 <= v < 128 for v in flags)
    print("direct checks, TF17 live", len(checks), flags[SAMPLES:].count(127))
    return bins, [point for point, mask in zip(sample, flags) if mask == 127]


def confidence(hits, count):
    # Invert the exact binomial CDF at 1%, with an upward endpoint.
    assert hits < count
    lo, hi = D(0), D(1)
    for _ in range(72):
        p = (lo+hi)/2
        total = term = (1-p)**count
        for j in range(hits):
            term *= (count-j)*p/((j+1)*(1-p))
            total += term
        if total > D(".01"):
            lo = p
        else:
            hi = p
    return hi


def content(live):
    factors = [(unit(k//2)[1], lucas(k//2)) for k in KS]
    hits = []
    for i, j in live:
        f, v = factors[i]
        g = gcd(pow(2, R+j, f)-1, f)*gcd(pow(2, R+j, v)+1, v)
        if g > 1:
            assert gcd(pow(2, R+j, f*v)+unit(KS[i])[0], f*v) == g
            hits.append((i, j))
    upper = confidence(len(hits), len(live))
    removed = [0]*BINS
    for _, j in set(hits):
        removed[j//BAND] += 1
    print("sample, survivors, hits, unique, upper", SAMPLES, len(live),
          len(hits), sum(removed), float(upper))
    return removed, upper


def last(j):
    return min(R+(j+1)*BAND, END)-1


def score(rows, removed, multiplier):
    miss = D(1)
    scores = []
    for j, row in enumerate(rows):
        good = sum(row[:3])-removed[j]
        miss *= (1-multiplier*17*EULER/(2*last(j)+1))**good
        scores.append(1-miss-LOSS)
    return scores


def calendar(bins, end, depth):
    rows = bins[depth-11][:end+1]
    launches = sum(sum(row[:3]) for row in rows)
    products = sum(row[3] for row in rows)
    squares = sum(sum(row[:3])*(2*last(j)-1) for j, row in enumerate(rows))
    squares += 2*last(end)-1
    prep = D(1000)+D(RAW)/1000+D(4**depth)/4_000_000
    other = prep+75*86400+launches+1+D(8*(RAW+launches))/LINK
    correction = D(".002")*products+D(".003")*max(WEIGHTS)
    step = PRICE*128*96/(9*16*92)
    base = other+correction+squares*step
    wide = other+correction+squares*step*101/96
    print("TF, counts, corrections, squares", depth, launches, products, squares)
    print("narrow years, wide years, saving %, speed", *(round(float(t), 7) for t in
          (base/YEAR, wide/YEAR, 100*(1-base/wide), wide/base)))
    if depth == 17:
        extra = D((6 << 20)*32)/LINK
        print("step us, margin us, extra us, transpose years, correction100 years",
              *(round(float(t), 6) for t in (step*10**6, (wide-base)*10**6/squares,
                extra*10**6, (base+extra*squares)/YEAR, (base+99*correction)/YEAR)))
        print("138000y step us, one-year seconds per power",
              float((138000*YEAR-other-correction)*10**6/squares),
              float(D(YEAR-75*86400)/(launches+1)))
    return base


def price(bins, removed, upper):
    rows = bins[-1]
    print("raw, bins, max corrections", RAW, BINS, max(WEIGHTS))
    for rate in (D(".5"), D(1), D(2)):
        odds = score(rows, removed, rate)
        j = next((i for i, value in enumerate(odds) if value >= D(".5")), None)
        print("rate, whole-panel odds, crossing bin", rate, float(odds[-1]), j)
        if j is None:
            continue
        print("r, before, after", last(j), float(odds[j-1]), float(odds[j]))
        if rate == 1:
            times = [calendar(bins, j, d) for d in range(14, 18)]
            print("TF17 saving %, speed vs TF14", float(100*(1-times[-1]/times[0])),
                  float(times[0]/times[-1]))
    lo, hi = D(0), D(8)
    for _ in range(60):
        mid = (lo+hi)/2
        if score(rows, removed, mid)[-1] < D(".5"):
            lo = mid
        else:
            hi = mid
    total = sum(sum(row[:3]) for row in rows)
    mean = sum(D(sum(row[:3]))*17*EULER/(2*last(j)+1) for j, row in enumerate(rows))
    debit = upper*total*17*EULER/(2*R+1)
    print("rate threshold, mean, content sensitivity lower mean",
          float(hi), float(mean), float(mean-debit))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 42
        bins, live = census()
        removed, upper = content(live)
        price(bins, removed, upper)
