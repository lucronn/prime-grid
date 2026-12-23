"""Search all integer-valued quadratic curves through Mersenne prime exponents."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations, count
from math import exp, expm1, fsum, isqrt, log, log1p, log2
import re
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_census import CURRENT, DATA, GAMMA, LIMIT, MINIMUM, PLAN, YEAR, checked_ms, pm1_model, range_data
from grid_companion_powers import GRID, LAST, WIDTH, viewer_sieve
from grid_select_conditional import DIGEST, LIST

EULER = (2, 2, 41)


def records():
    raw = gzip.decompress(LIST.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    body = raw.decode().split('<table id="report1"')[1].split('</table>', 1)[0]
    ps = [int(p) for p in re.findall(r'<sup><a href="/M(\d+)"', body)]
    assert len(ps) == 52 and ps == sorted(set(ps))
    assert ps[9] == 89 and ps[-2:] == [82_589_933, 136_279_841]
    return ps[9:]


def value(curve, n):
    a, b, c = curve
    return (a*n+b)*n//2+c


def represents(curve, p):
    a, b, c = curve
    disc = b*b+8*a*(p-c)
    if disc < 0:
        return False
    root = isqrt(disc)
    return root*root == disc and any((r-b) % (2*a) == 0 for r in (root, -root))


def differences(gap):
    """All positive input differences and the corresponding divided differences."""
    twice = 2*gap
    pairs = []
    for d in range(1, isqrt(twice)+1):
        quotient, rem = divmod(twice, d)
        if rem == 0:
            pairs.append((d, quotient))
            if quotient != d:
                pairs.append((quotient, d))
    return pairs


def search(ps):
    # Translate p to input 0. Reflect so q is at u>0. Allow either sign at r.
    masks = {}
    attempts = 0
    for i, p in enumerate(ps):
        rows = [(j, differences(ps[j]-p)) for j in range(i+1, len(ps))]
        for (j, left), (k, right) in combinations(rows, 2):
            signed = right + [(-v, -t) for v, t in right]
            attempts += len(left)*len(signed)
            mask = (1 << i) | (1 << j) | (1 << k)
            for u, s in left:
                for v, t in signed:
                    if u == v or s == t or (t-s) % (v-u):
                        continue
                    a = (t-s)//(v-u)
                    b = s-a*u
                    if (a+b) % 2:
                        continue
                    # Translation preserves b²-8ac. Choose 0 <= b <= |a|.
                    disc = b*b-8*a*p
                    period = 2*abs(a)
                    b %= period
                    b = min(b, period-b)
                    c, rem = divmod(b*b-disc, 8*a)
                    assert rem == 0
                    key = a, b, c
                    masks[key] = masks.get(key, 0) | mask
    counts = Counter(mask.bit_count() for mask in masks.values())
    print("Records, input pairs, number of curves by coverage", len(ps), attempts, counts)
    maximum = max(counts)
    best = [curve for curve, mask in masks.items() if mask.bit_count() == maximum]
    for curve in best:
        truth = [p for p in ps if represents(curve, p)]
        assert truth == [p for i, p in enumerate(ps) if masks[curve] >> i & 1]
        print("Leader and matches", curve, truth)
    if len(ps) == 43:
        for start in (0, 19, 29):
            sizes = Counter((m >> start).bit_count() for m in masks.values())
            print("Index, curves covering at least three", 10+start,
                  {n: v for n, v in sizes.items() if n >= 3})
            if start:
                assert max(sizes) == 3
    return best


def monic(ps):
    # Independent two-point search using q-p=(x-y)(x+y+b), b in {0,1}.
    masks = {}
    for (i, p), (j, q) in combinations(enumerate(ps), 2):
        for u in range(1, isqrt(q-p)+1):
            v, rem = divmod(q-p, u)
            if rem:
                continue
            b = (v-u) % 2
            y = (v-u-b)//2
            curve = (2, 2*b, p-y*(y+b))
            assert value(curve, y+u) == q
            masks[curve] = masks.get(curve, 0) | (1 << i) | (1 << j)
    counts = Counter(m.bit_count() for m in masks.values())
    print("Monic, coverage and leaders", len(ps), counts,
          [c for c, m in masks.items() if m.bit_count() == max(counts) > 2])


def published_rule(ps):
    exact, close, errors = [], [], []
    for index, p in enumerate(ps, 10):
        # The boundary for rounding up to n is n²+40.75.
        n = isqrt(p-41)
        y = value(EULER, n)
        assert (p == y) == represents(EULER, p)
        if y == p:
            exact.append(p)
        if (10*n+4)**2 < 25*(4*p-163) < (10*n+6)**2:
            close.append(p)
        if index >= 30:
            errors.append(abs(p-y))
        if index in (38, 52):
            print("Quoted match, n, actual curve value", p, n, y)
    print("Euler exact, d<0.1, mean absolute error #30-52", exact, close, fsum(errors)/len(errors))
    assert exact == [2203, 9941] and 174253241 == 53*3287797
    assert value(EULER, 15477) == 239553047


def points(curve, low, high):
    """Distinct values for both integer branches of an upward curve in [low, high)."""
    a, b, c = curve
    assert 0 <= b <= a and a > 0 and high > c
    bound = (isqrt(b*b+8*a*(high-c))+b)//(2*a)
    ys = {value(curve, n) for n in range(-bound, bound+1)}
    return sorted(p for p in ys if low <= p < high)


def grid_primes(ys):
    html = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = html[html.index("function at(n"):html.index("function screen(p)")]
    trial = html[html.index("function smallFactor(n)"):html.index("function describe(n")]
    code = f"""
    const W={WIDTH}, X=W>>1, C=X, both=true, downward=false, rowCount=W;
    {mapping}
    {trial}
    const prime = [];
    for (const n of {ys}) {{
        const p=at(n,false), q=at(n,true);
        if (valueAt(p.x,p.y)!==n || valueAt(q.x,q.y)!==n ||
            p.x+q.x!==W || p.y+q.y!==W) throw Error("mirror");
        prime.push(smallFactor(n)===0);
    }}
    process.stdout.write(Buffer.from(prime));
    """
    flags = list(viewer_sieve(LAST, code))
    assert flags == [int(fmpz(y).is_prime()) for y in ys]
    return [p for p, flag in zip(ys, flags) if flag]


def listed(ps, labels, bits, pm):
    survive = pm1_model(DATA/"pm1prob.c")
    out = []
    for p in ps:
        pos = labels.searchsorted(p)
        if pos == len(labels) or labels[pos] != p:
            continue
        s = survive(p, *pm[p]) if p in pm else 1.0
        u = (int(bits[pos])-1)/(GAMMA*p*s)
        out.append((p, -log1p(-u)))
    return out


def neighbor_check(ps, labels):
    """One-sided conditional reference for listing counts within disjoint triplets."""
    def nearest(p, step):
        return next(q for q in count(p+step, step) if fmpz(q).is_prime())

    triples = np.array([(nearest(p, -2), p, nearest(p, 2)) for p in ps])
    assert np.unique(triples).size == triples.size
    assert MINIMUM <= triples.min() and triples.max() < LIMIT
    flags = labels[labels.searchsorted(triples)] == triples
    histogram = Counter(flags.sum(axis=1).tolist())
    distribution = np.ones(1)
    for k in (1, 2):
        for _ in range(histogram[k]):
            distribution = np.convolve(distribution, [(3-k)/3, k/3])
    observed = int(flags[:,1].sum())
    tail = distribution[observed-histogram[3]:].sum()
    assert abs(distribution.sum()-1) < 1e-12
    print("Listed left, target, right. Triplet histogram and upper tail",
          flags.sum(axis=0).tolist(), histogram, tail)
    return observed


def lower_tail(exposures, multiplier):
    """Probability of at most one hit, with independent miss probabilities exp(-H)."""
    log_zero = -multiplier*fsum(exposures)
    return log_zero+log1p(fsum(expm1(multiplier*h) for h in exposures))


def historical_weights(old):
    # Use the coarse unscreened Wagstaff rates on historical prime exponents.
    history = [(p, -log1p(-exp(GAMMA)*log2(p)/p)) for p in old]
    chance = -expm1(-fsum(h for p, h in history))
    print("Historical prime exponents, expected hits, chance of at least one", len(old),
          fsum(-expm1(-h) for p, h in history), chance)
    return history


def transfer(history, current):
    step = checked_ms()["checked_ms"]/1000
    assert all(p != CURRENT for p, h in current)
    assert sum(p for p, h in current[:13])*step <= YEAR < sum(p for p, h in current[:14])*step
    print("In plan, days at 13 and 14 shortest, top 13 baseline probability",
          sum(p <= PLAN for p, h in current),
          [sum(p for p, h in current[:k])*step/86400 for k in (13, 14)],
          -expm1(-fsum(sorted((h for p, h in current), reverse=True)[:13])))
    for alpha in (0, .5, 1, 1.5):
        weights = [h*(p/1e8)**alpha for p,h in history]
        ranked = sorted((h*(p/1e8)**alpha for p,h in current), reverse=True)
        top = fsum(ranked[:13])
        need = log(2)/top
        # Upper endpoint of the one-sided sensitivity calculation.
        left, right = 0., 1.
        while lower_tail(weights, right) > log(.05):
            right *= 2
        for _ in range(55):
            mid = (left+right)/2
            if lower_tail(weights, mid) > log(.05):
                left = mid
            else:
                right = mid
        # Independent recurrence for zero or one hit, with the same inputs.
        zero, one = 1., 0.
        for h in weights:
            miss = exp(-right*h)
            zero, one = zero*miss, one*miss+zero*(1-miss)
        assert abs(zero+one-.05) < 1e-12
        print("Growth, coefficient for 50%, log10 historical tail, coefficient at 5% tail, 13-slot and all chances",
              alpha, need, lower_tail(weights, need)/log(10), right,
              -expm1(-right*top), -expm1(-right*fsum(ranked)))


def main():
    ps = records()
    published_rule(ps)
    monic(ps)
    monic(ps[19:])
    winner, = search(ps[:9])
    assert winner == (22, 6, 89)
    assert search([p for p in ps if p < 100_000]) == search(ps) == [winner]
    old = grid_primes(points(winner, ps[8]+1, 80_000_000))
    assert set(old).intersection(ps) == {1_257_787}
    assert [p for p in ps if 100_000 <= p < 80_000_000] == ps[19:-2]
    historical_weights(old)
    history = historical_weights([p for p in old if p >= 100_000])
    labels, depths, _, pm = range_data()
    for curve in (EULER, winner):
        ys = points(curve, MINIMUM, LIMIT)
        primes = grid_primes(ys)
        live = listed(primes, labels, depths, pm)
        assert len(live) == neighbor_check(primes, labels)
        assert [int(p) for p in labels if represents(curve, int(p))] == [p for p, h in live]
        print("Curve, values, prime exponents, in census", curve, len(ys), len(primes), len(live))
        print("All listed chance", -expm1(-fsum(h for p,h in live)))
        if curve == winner:
            first = live[0][0]
            y, x = divmod(LAST-first, WIDTH)
            assert first == value(winner, 5504)
            print("First surviving exponent, column and row", first, x, y)
            transfer(history, live)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    main()
    print("CPU seconds", process_time()-start)
