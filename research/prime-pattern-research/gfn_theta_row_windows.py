"""Check bounded cyclic geometry on the complete 40-bit row population."""

from cmath import exp as cexp
from collections import Counter
from decimal import Decimal as D, getcontext
from itertools import combinations, product
from math import comb, isqrt, pi, prod


getcontext().prec = 60
N = 2766
P = N+1
M = 5394290
UPPER = D("1.2")
TARGET = D(".500087571661")
ULP = D("1e-34")
LOSS = (D(".0040042001") + D(M)/(2**23 * 131071)
        + 2*UPPER**2/131069 + D(P*1383)/2**128 + ULP)


def lower(value):
    return int(value*10**12)/10**12


def remainder(z):
    return (1-(1+2*z)*(-2*z).exp())/z**2 if z else D(2)


def lengths(h):
    return [h]+[2**i for i in range(9, -1, -1)]+[1]


def pooled(nominal):
    return D("1.781072417990197")*M*40*(1 if nominal else D(".99"))/333192839


def rotations(c, t):
    # The upper secant at the two endpoints is exponential times a linear function.
    slope = ((2*(N*c-t)).exp()-1)/N
    assert 0 < slope < 2*c
    fixed = lengths(1024)[1:]
    a = (-2*c).exp()
    powers = [(b, a**b) for b in fixed]
    average = prod((1+p)/2 for b, p in powers)
    first = sum(b*p/(1+p) for b, p in powers)

    def guarantee(h):
        w = a**h
        return 1-LOSS-average*((1+w)*(1+slope*first)+slope*h*w)/2

    return guarantee


def first_passing(score, high=1024):
    if score(high) < TARGET:
        return None
    low = 0
    while high-low > 1:
        mid = (low+high)//2
        if score(mid) >= TARGET:
            high = mid
        else:
            low = mid
    assert score(high-1) < TARGET <= score(high)
    return high


def last_cap(score):
    low, high = 440, 570
    while high-low > 1:
        mid = (low+high)//2
        if score(D(mid)/10**6) >= TARGET:
            low = mid
        else:
            high = mid
    assert score(D(low)/10**6) >= TARGET > score(D(high)/10**6)
    return low


def series(t, n):
    a = (-2*t/n).exp()
    terms = [D(1)]
    for _ in range(2048):
        terms.append(terms[-1]*a)
    return terms


def average(values):
    # K=uniform(0,...,1023)+fair bit+h times another fair bit.
    prefix = [D(0)]
    for a, b in zip(values, values[1:]):
        prefix.append(prefix[-1]+a+b)
    return lambda h: (prefix[1024]+prefix[h+1024]-prefix[h])/4096


def affine(t):
    terms = series(t, P)
    miss = average(terms)
    spread = D(".002")*UPPER-UPPER**2/P
    assert D(".002") > 2*UPPER/P
    weighted = [D(0)]
    for k, a in enumerate(terms[1:], 1):
        z = k*t/P
        coefficient = (1-(1+2*z)*a)/z**2
        weighted.append(coefficient*spread*k*(P-k)/(P*(P-1)))
    penalty = average(weighted)
    for d in (4, 40, 41, 461, 1383):
        def score(h):
            return 1-LOSS-miss(h)-1383*penalty(h)/d
        h = next((k for k in range(1, 1025) if score(k) >= TARGET), None)
        print("Slopes", d, "h", h, "first", lower(score(h)) if h else "-",
              "full", lower(score(1024)))
        deployment = {41: 1022, 461: 927, 1383: 920}
        if d in deployment:
            fixed = deployment[d]
            print("Fixed", d, fixed, lower(score(fixed)))
            assert score(fixed) >= TARGET
        if t == pooled(False):
            if d == 40:
                assert h is None
            if d == 41:
                assert score(1024) >= TARGET
            if d == 1383:
                assert h <= 921
                print("Full class", [lower(score(k)) for k in (919, 920, 921)])


def waves(frequency, size):
    # For frequency three this bounds the entire remaining tail.
    x = D("3.14159")*frequency/N
    denom = x-x**3/6
    if frequency >= 3:
        return min(D(size), 1/denom)**2
    k = (size*frequency) % N
    k = min(k, N-k)
    y = D("3.14160")*k/N
    term = total = y
    for j in range(2, 14, 2):
        term *= -y*y/(j*(j+1))
        total += term
    return min(D(size), total/denom)**2


def spectral(t):
    half = 1024
    c = remainder(half*t/N)
    ordinary = 1-LOSS-average(series(t, N))(half)
    print("RMS .022 score", lower(ordinary-26*D(".022")**2))
    assert ordinary-26*D(".022")**2 >= TARGET
    assert D(256)/(2*N)*(D(".5")-512*UPPER/N)**2 > D(".022")**2
    across, adjacent, opposite = [], [], []
    for r in (1, 2, 3):
        all_edges = sum(waves(r, b) for b in lengths(half))
        # The first block and the subsequent selection have identical length.
        whole = waves(r, 2*half)
        separate = 4*waves(r, half) if r != 1 else 0
        adjacent.append(((2+c)*all_edges/8 + c*whole/4)/N)
        value = ((2+c)*all_edges/8 + c*separate/4)/N
        opposite.append(value)
        if r == 1:
            rest = sum(waves(r, b) for b in lengths(half)[1:])
            value = ((2+remainder(1536*t/N))*rest
                     + (c+remainder(512*t/N))*(rest+2*waves(r, half)))/(16*N)
        across.append(value)
    for label, values in (("adjacent", adjacent), ("opposite", opposite), ("two", across)):
        def score(limit):
            assert limit < 2*t/N
            return ordinary-max(values)*(limit*t-t*t/N)
        cap = last_cap(score)
        print(label, "spectral", [round(float(v), 6) for v in values],
              "max c ppm", cap, "scores",
              [lower(score(D(i)/10**6)) for i in (460, 480, 500)])
        if label == "two":
            assert score(D(".0005")) >= TARGET


def interval_witness():
    n, m, q = N, 580, D(".998")
    assert pooled(True) < (1-q)*m < UPPER
    zero = q**(D(2048*m)/n)
    weight = q**(m-2)*(1-q)**2
    assert zero*(D(1)/q).ln()*m/n > weight*comb(m, 2)/n
    pairs = sum((b-j)*(m-j) for b in (1024, 512) for j in range(1, min(b, m)))
    upper = 1-zero-weight*pairs/n
    # All selected heavy coordinates have a single possible prime.
    even = [(1+D(".996")**k)/2 for k in range(m+1)]
    totals = []
    for shift in (0, 359):
        groups = [(0, 1024)]
        start = 1024+shift
        for size in lengths(1024)[1:]:
            groups.append((start, start+size))
            start += size
        total = D(0)
        for row in range(n):
            failure = D(1)
            for left, right in groups:
                k = sum(max(0, min(right, a+m)-max(left, a)) for a in (row, row-n))
                failure *= even[k]
            total += 1-failure
        totals.append(total/n)
    print("Interval upper", upper, "actual", [lower(v) for v in totals])
    assert max(totals) <= upper < D(".50")


def signed_slopes():
    assert all(P % d for d in range(2, isqrt(P)+1))
    powers = {pow(2, i, P) for i in range(461)}
    assert pow(2, 461, P) == 1 and len(powers) == 461
    signed = set()
    reps = []
    for c in range(1, P):
        if c not in signed:
            reps.append(c)
            signed.update(s*c*e % P for e in powers for s in (-1, 1))
    assert len(signed) == P-1 and len(reps) == 3
    print("Signed cosets", reps)
    for c in range(1, 42):
        step = pow(c, -1, P)
        for size in (1, 17, 512, 921, 1024):
            chosen = {i*step % P for i in range(size)}
            runs = sum((i-1) % P not in chosen for i in chosen)
            assert runs == min(size, c)
    # Exact ordered and unordered controls on smaller prime circles.
    for p in (7, 13, 17):
        n = p-1
        for pair in combinations(range(p), 2):
            counts = Counter()
            for a in range(1, n//2+1):
                for shift in range(p):
                    counts[tuple(sorted((a*x+shift) % p for x in pair))] += 1
            assert len(counts) == comb(p, 2) and set(counts.values()) == {1}
        half = n//2
        # A short consecutive cluster can have substantial shift variance.
        mass = [1]*half+[0]*(p-half)
        for k in (2, 3, half):
            means = []
            for a in range(1, n//2+1):
                means.extend(sum(mass[(a*i+shift) % p] for i in range(k))
                             for shift in range(p))
            avg = D(k*half)/p
            variance = sum((x-avg)**2 for x in means)/len(means)
            predicted = D(half*(p-half)*k*(p-k))/(p*p*(p-1))
            assert abs(predicted-variance) < D("1e-50")
            assert sum((x-avg)**2 for x in means[:p])/p > predicted
    assert len({3*i % 15 for i in range(8)}) == 5


def small_arc():
    # Four rows, then two, one and an implicit singleton, on 14 ranks.
    n = 14
    points = [cexp(2j*pi*i/n) for i in range(n)]
    for second in (4, 7):
        blocks = [range(4), range(second, second+2), [second+2], [second+3]]
        for r in range(1, n):
            values = [sum(points[i*r % n] for i in group) for group in blocks]
            total = sum(abs(v)**2 for v in values)
            whole = abs(sum(values))**2
            for flag in (0, 1):
                observed = sum(abs(sum(v*k for v, k in zip(values, (flag,)+bits)))**2
                               for bits in product(range(2), repeat=3))/8
                assert abs(observed-(total+2*flag*whole)/4) < 1e-10
            if second == 7 and r % 2:
                for a, b in product(range(2), repeat=2):
                    observed = sum(abs(sum(v*k for v, k in zip(values, (a, b)+bits)))**2
                                   for bits in product(range(2), repeat=2))/4
                    expected = (total+(2*(a != b)-1)*abs(values[0])**2)/4
                    assert abs(observed-expected) < 1e-10
    # Even probabilities by direct enumeration and by sign products.
    probs = [D(i)/100 for i in (1, 5, 19, 20, 22, 27, 30, 43)]
    groups = [range(4), range(4, 6), [6], [7]]
    direct = sum(prod(p if bit else 1-p for bit, p in zip(bits, probs))
                 for bits in product(range(2), repeat=8)
                 if all(sum(bits[i] for i in group) % 2 == 0 for group in groups))
    identity = prod((1+prod(1-2*probs[i] for i in group))/2 for group in groups)
    assert direct == identity
    print("Small even probability", direct)


def y_descent(width, live, marks, shorter):
    start, stop = 0, width
    visits = replies = 0
    while len(live) > 1:
        mid = len(live)//2
        cut = live[mid-1]+1
        first = start, cut, live[:mid]
        other = cut, stop, live[mid:]
        if shorter and cut-start > stop-cut:
            first, other = other, first
        a, b, _ = first
        queried = ((1 << b)-1) ^ ((1 << a)-1)
        visits += b-a
        replies += 1
        if (queried & marks).bit_count() % 2:
            start, stop, live = first
        else:
            start, stop, live = other
    return (marks >> live[0]) & 1, visits, replies


def physical_intervals():
    width = 10
    trials = failures = 0
    for support in range(1, 1 << width):
        live = tuple(j for j in range(width) if support >> j & 1)
        marks = support
        while True:
            hit, visits, replies = y_descent(width, live, marks, True)
            assert hit or marks.bit_count() % 2 == 0
            assert visits < width and replies <= (len(live)-1).bit_length()
            failures += y_descent(width, live, marks, False)[1] >= width
            trials += 1
            if not marks:
                break
            marks = (marks-1) & support
    assert failures > 0 and trials == 3**width-1
    print("Interval y cases and left-only excess", trials, failures)
    for h in (920, 927, 931, 991, 1022, 1024):
        sizes = lengths(h)
        before = 0
        for j, k in enumerate(sizes):
            paid = j+1 if j+1 < len(sizes) else j
            assert paid+(k-1).bit_length() <= 11
            current = k if j+1 < len(sizes) else 0
            assert before+current+k-1 <= h+1023
            before += current
        assert before == h+1023  # All-even descent, also when last row is empty.
        budget = (h+1023)*N+N-1
        print("h, visits, seconds/visit", h, budget, 26074727.385/budget)


if __name__ == "__main__":
    interval_witness()
    signed_slopes()
    small_arc()
    physical_intervals()
    for nominal in (True, False):
        t = pooled(nominal)
        print("Mean", t)
        for cap in (2030*UPPER/M, D(".0005")):
            score = rotations(cap, t)
            first = first_passing(score)
            print("Rotation cap", float(cap), "first", first,
                  "preceding/chosen/full", [lower(score(k)) for k in (first-1, first, 1024)])
            h = 991 if cap == D(".0005") else 931
            print("Fixed", h, lower(score(h)))
            assert score(h) >= TARGET
        print("Max rotation cap ppm", last_cap(lambda bound: rotations(bound, t)(1024)))
        spectral(t)
        affine(t)
