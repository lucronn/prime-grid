"""Two rounded offsets, a bounded stopping score and residue-aware replies."""

from cmath import exp, pi
from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, isqrt

import prime_norm_window_wheel_offsetmask as offset
import prime_norm_window_wheel_pairwords as words
import prime_norm_window_wheel_repack as repack


G = 16
B = 36
RAW = 2**19
PAD = 364989
OLD = 228724
R_BITS = offset.draw.SLOPE_BITS
T_BITS = R_BITS-88
UNIT = D(1)
HALF = D(".5")


def score(j):
    return int(1 <= j <= 2)-2*int(j >= 4)


def first_read(hits, width):
    q = 2**(width-2)
    return sum(4*i+1 for i in hits) % (4*q)


def resolve(hits, n, width):
    """Return a nominated zero-based slot and the number of second reads."""
    q = 2**(width-2)
    assert n <= q
    word = first_read(hits, width)
    residue = word % 4
    if residue in (0, 3):
        return None, 0
    if residue == 1:
        return (word//4 if word//4 < n else None), 0
    reps = [i for i in range(n) if i < (word//4-i) % q < n]
    if not reps:
        return None, 0
    second = sum(4*i+1 for i, x in enumerate(reps[:-1]) if x in hits) % (4*q)
    if second == 0:
        return reps[-1], len(reps)-1
    if second % 4 != 1 or second//4 >= len(reps)-1:
        return None, len(reps)-1
    return reps[second//4], len(reps)-1


def reply_checks():
    counts = Counter()
    for width in range(4, 8):
        n = 2**(width-2)
        for size in range(6):
            for hits in combinations(range(n), size):
                found, extra = resolve(hits, n, width)
                assert extra < n//2
                assert score(size) >= size-comb(size, 2)
                if size in (1, 2):
                    assert found in hits
                    counts["recovered"] += 1
                    counts["wrap"] += sum(hits) >= n
                elif size <= 4:
                    assert found is None
                    counts["skipped"] += 1
                else:
                    counts["false"] += found is not None and found not in hits
    for pair in ((0, 1), (0, OLD-1), (OLD-1, OLD-2), (1, 2**18-OLD)):
        assert resolve(pair, OLD, 20)[0] in pair
    assert first_read((0, 1), 20) == first_read((40000, 222145), 20)
    assert resolve((40000, 222145), OLD, 20)[0] in (40000, 222145)
    assert counts["false"] and counts["wrap"]
    print("replies", dict(counts))


def kernel(width, q):
    if q is None:
        counts = Counter(2+x+y for x in range(width//2) for y in range(width//2))
    else:
        counts = Counter(1+((1+x+y)*width+u)//q
                         for x in range((q-1)//2) for y in range((q+1)//2) for u in range(q))
    total = sum(counts.values())
    return {i: F(n, total) for i, n in counts.items()}


def transform(values, size, index):
    return sum(float(value)*exp(2j*pi*index*j/size) for j, value in values.items())


def mini_score(v, t):
    labels = [17+72*(v+i*(1+2*t)) for i in range(6)]
    live = [n for n in labels if all(n % p for p in (7, 11, 13))]
    primes = sum(all(n % d for d in range(2, isqrt(n)+1)) for n in live)
    slots = max(5, len(live))
    selected = 4
    mass = sum(score(j)*comb(primes, j)*comb(slots-primes, selected-j)
               for j in range(selected+1))
    return F(mass, comb(slots, selected))


def kernels():
    vlen, tlen = 32, 16
    # When the denominator exceeds the width, rounding can leave the padded box.
    assert max(kernel(8, 11)) == 9
    qs = (3, 5, 7)
    a = {q: kernel(16, q) for q in (*qs, None)}
    b = {q: kernel(8, q) for q in (*qs, None)}
    assert all(sum(row.values()) == 1 for row in (*a.values(), *b.values()))
    real = {}
    reference = {}
    for i, j in product(range(17), range(9)):
        real[i, j] = sum(a[q].get(i, 0)*b[q].get(j, 0) for q in qs)/F(len(qs))
        reference[i, j] = a[None].get(i, 0)*b[None].get(j, 0)
    assert sum(real.values()) == sum(reference.values()) == 1
    error = {key: float(real[key]-reference[key]) for key in real if real[key] != reference[key]}
    modes = []
    differences = 0
    for h, k in product(range(vlen), range(tlen)):
        left = [transform(a[q], vlen, h) for q in qs]
        right = [transform(b[q], tlen, k) for q in qs]
        vref = transform(a[None], vlen, h)
        tref = transform(b[None], tlen, k)
        mean = sum(x*y for x, y in zip(left, right))/len(qs)
        mismatch = abs(mean-vref*tref)
        bound = sum(abs(x-vref)+abs(y-tref) for x, y in zip(left, right))/len(qs)
        actual = sum(w*exp(2j*pi*(h*i/vlen+k*j/tlen)) for (i, j), w in error.items())
        assert abs(actual-(mean-vref*tref)) < 1e-12 and mismatch <= bound+1e-12
        differences += abs(mean-sum(left)*sum(right)/len(qs)**2) > 1e-10
        modes.append(mismatch)
    assert differences
    norm = max(modes)
    print("modes", len(modes), "different from independent q", differences, "max", norm)
    for start in (44, 1432):
        values = {(i, j): float(mini_score(start+i, j)) for i in range(vlen) for j in range(tlen)}
        mass = sum(w*w for w in values.values())
        changed = {(i, j): sum(w*values[(i+u) % vlen, (j+v) % tlen]
                               for (u, v), w in error.items()) for i, j in values}
        raw = sum(x*x for x in changed.values())
        cropped = sum(x*x for (i, j), x in changed.items() if i < vlen//2 and j < tlen//2)
        assert 0 < cropped < raw <= norm*norm*mass+1e-12
        print("mini score", start, "cropped, full and ceiling", cropped, raw, norm*norm*mass)
    for q, width, p in product(qs, (16, 8), (13, 17)):
        for h in range(1, q):
            for u in range(q):
                t, rem = divmod(h*width+u, q)
                assert (1+t) % p == (1+(h*(width % p)+u-rem)*pow(q, -1, p)) % p


def rectangles():
    # For a fixed coordinate in each triangular sum the other is uniform.
    cases = 0
    for origin in (0, 173):
        for outer, shift in product(range(1, 6), range(1, 5)):
            starts = range(19+outer, 19+outer+37)
            slopes = range(origin+shift, origin+shift+7)
            for i in range(4):
                rows = [{v+i*(1+2*t) for v in starts} for t in slopes]
                common = set.intersection(*rows)
                full = set.union(*rows)
                reach = 2*i*(len(slopes)-1)
                assert len(common) == len(starts)-reach
                assert len(full) == len(starts)+reach
                for anchor in common:
                    assert all(anchor-i*(1+2*t) in starts for t in slopes)
                cases += 1
    print("translated rectangular anchors", cases)


def stopping():
    # Treat all occupancies of four or more as an immediate false proof.
    checked = failures = 0
    for row in product(range(6), repeat=5):
        if sum(row) != 5:
            continue
        good = F(row[1]+row[2], 5)
        bad = F(row[4], 5)
        clean = good-2*bad
        assert clean >= F(sum((j-comb(j, 2))*n for j, n in enumerate(row)), 5)
        for step in range(13):
            target = F(step, 12)
            actual = good+(1-good-bad)*target
            lower = target+(1-target)*clean
            if step <= 8:
                assert actual >= lower
            else:
                failures += actual < lower
            checked += 1
    assert failures
    print("one-step comparisons", checked, "outside failures", failures)
    mixtures = 0
    for left, right in combinations(range(7), 2):
        target = F(1, 8)
        # Two fixed hidden states with iid panels conditional on that state.
        states = [(F(i, 12), F(6-i, 72)) for i in (left, right)]
        for g in range(1, 9):
            ideal = 1-(1-target)**g
            assert 1-(1-target)**(g-1) <= F(2, 3)
            for good, bad in states:
                shortfall = max(0, target-good+2*bad)
                direct = good*sum((1-good-bad)**j for j in range(g))
                assert direct >= ideal-g*shortfall
                mixtures += 1
    print("conditional product comparisons", mixtures)


def constants():
    _, m, rate = offset.geometry(G, B)[4]
    assert m == PAD and T_BITS-1 > 166096531
    assert 8+128*(B+1)+121 < T_BITS-1
    assert D("10.4")**128/factorial(128) < repack.EPS/2
    assert RAW*2*D(2)**-88 <= D(2)**-68
    assert 1+2*RAW*(1+D(2)**-88) < 2**21
    q = D(2)**63
    count = 2*q/(2*q).ln()-D("1.25506")*q/q.ln()
    failure = G*((1-2*count/q)**4096+6*D(2)**-102)+offset.caps.N*D(2)**-86
    assert failure < D(2)**-59
    delta = offset.ERROR[False]
    error = 4*delta*((1+D(2)**-80)*(1+D(2)**-88)).sqrt()
    a, d, _, _, loss, extra = offset.coefficients(G, B, m, rate, False, False)
    assert extra == 0
    print("sampling and guard, delta, transfer, loss", *(f"{x:.15g}" for x in (failure, delta, G*error, loss)))
    return a, d/2, loss, error


def crossing():
    a, d, loss, error = constants()
    def net(k):
        target = k*(a-(k-1)*d)
        assert 0 <= target < HALF
        gross = 1-(1-target)**G
        assert gross < F(2, 3)
        # One unit of score loss per step, also on the final panel.
        result = gross-G*error-loss
        recursive = D(0)
        for _ in range(G):
            recursive += (1-recursive)*target
        assert abs(recursive-gross) < D("1e-60")
        return result
    assert a > 2*OLD*d
    lo, hi = 0, OLD
    while hi-lo > 1:
        mid = (lo+hi)//2
        if net(mid) >= HALF:
            hi = mid
        else:
            lo = mid
    assert net(lo) < HALF <= net(hi)
    for k in (lo, hi, OLD):
        print("cap", k, G*k, "score", f"{k*(a-(k-1)*d):.15f}", "net", f"{net(k):.15f}")
    # Without active slope smoothing, slope mixtures can defeat the naive branch.
    x = RAW*offset.caps.PU
    prob = (RAW-1)*offset.caps.PU
    gamma, beta = D(OLD)/PAD, D(OLD*(OLD-1))/(PAD*(PAD-1))
    low = x*(gamma-beta/2)
    high = x*gamma
    ideal = 1-(1-OLD*(a-(OLD-1)*d))**G
    mixture = 1-prob*(1-low)**G-(1-prob)*(1-high)**G
    assert PAD-1 <= 1+(RAW-1)*(repack.survival(B)[1]+repack.EPS)
    assert mixture < ideal
    print("no-jitter mixture and ideal", f"{mixture:.14f}", f"{ideal:.14f}")
    return hi


def price(k):
    cash, batch, other, tape, jobs = offset.cost(G, B, False, False)
    old = D("5.2853007185062")
    extra = G*498//8
    assert extra*8 == G*498
    setup = D(extra)/10**9+D(extra*(jobs+1))/repack.TRANSPORT
    budget = list(words.cuts(k, 20, True))
    replies = G-1+len(budget)
    assert replies == 22 and sum(n for n, _ in budget) == k
    table = k+468
    addresses = D(G*k+k+table)/10**6+D(3*(G*k+table+replies))/repack.TRANSPORT
    price_per_us = D(jobs*65536*G)/10**6
    # Charge all padded batches on both success and failure.
    remaining = cash-setup-replies-addresses
    print("tape, setup, cost per extra us, replies", tape+extra, setup, price_per_us, replies)
    print("prefixes", [n for n, _ in budget])
    print("break-even us", (remaining-G*k*old)/price_per_us)
    target = D(".003")*offset.caps.YEAR
    print(".3 percent cutoff", (remaining-G*k*old-target)/price_per_us)
    fixed = D(75*86400+9400*G+1)+offset.caps.N*D(".0010003")
    fixed += offset.draw.PRIMARY+offset.draw.REPLAY
    assert abs(cash+batch+other+G+fixed-offset.caps.YEAR) < D("1e-45")
    for us in range(3):
        free = remaining-us*price_per_us
        saving = free-G*k*old
        year = offset.caps.YEAR
        print("us, net free, rate, saved s, %, speed", us, f"{free:.5f}",
              f"{free/(G*k):.10f}", f"{saving:.4f}", f"{100*saving/year:.8f}",
              f"{year/(year-saving):.10f}")


if __name__ == "__main__":
    reply_checks()
    kernels()
    rectangles()
    stopping()
    price(crossing())
