"""Finite-mask and address bounds for the independent long panels."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, gcd, isqrt, prod

import prime_norm_window_wheel_buchstab as draw
import prime_norm_window_wheel_caps as caps
from prime_norm_window_wheel_livework import PRIME_COUNTS


EPS = D(2)**-120
ONE = D(1)
WHEEL = 25
LIMIT = 4096
TRANSPORT = 320 * 10**9
PER_RANK = D("1e-6")
PI_WHEEL = 2063689


def quartic(x):
    y = x*(x-15)
    return y*y + 55*y - 135*x + 1024


def valuation(n):
    return (abs(n) & -abs(n)).bit_length()-1


def denominators(nodes):
    return max(valuation(prod(a-b for b in nodes if b != a)) for a in nodes)


def polynomial_checks():
    roots = [2, 4, 8, 16]
    assert quartic(1) == 315 and quartic(0) == 1024
    assert denominators(roots) == 6 and denominators(roots+[32]) == 10
    assert denominators([2, 4, 6, 8, 10]) == 7
    for x in range(1024):
        assert quartic(x) == prod(x-a for a in roots)
        assert quartic(x)*(x-32) == prod(x-a for a in roots+[32])
        if x%2 == 0:
            assert quartic(x)%32 == 0
            assert prod(x-a for a in (2, 4, 6, 8))%128 == 0
    for j in range(1, 32):
        assert quartic(2**j)%1024 == 0
        assert quartic(2**j)*(2**j-32)%32768 == 0
    assert all(quartic(x)%1024 for x in (3, 6, 12))
    assert all(quartic(x)%1024 == 0 for x in (24, 48))
    # This three-root polynomial fails first at 16, the four-root
    # polynomial at one more bit fails at 32.
    assert valuation(prod(16-a for a in roots[:3])) == 6
    assert valuation(quartic(32)) == 10
    print("quartic", quartic(1), "inverse", pow(315, -1, 1024),
          "repeats", [quartic(x)%1024 for x in (3, 6, 12, 24)])


def labels():
    for start, stop in ((0, 256), (1024, 1536)):
        counts = Counter()
        for j in range(start, stop):
            n = 17+72*j
            if gcd(n, 5*7) != 1:
                continue
            prime = all(n%p for p in range(2, isqrt(n)+1))
            if gcd(n, 11*13) > 1:
                assert not prime
                counts["struck"] += 1
                continue
            repeated = any(n%(p*p) == 0 for p in range(2, isqrt(n)+1))
            divisors = sum(n%d == 0 for d in range(1, isqrt(n)+1))
            norms = sum(isqrt(n-2*b*b)**2 == n-2*b*b
                        for b in range(1, isqrt(n//2)+1))
            counts["live"] += 1
            counts["prime"] += prime
            counts["repeat"] += repeated
            counts["zero norm"] += norms == 0
            for name, x in (("norm", norms), ("divisor", divisors)):
                word = quartic(x)*1011%1024
                if not repeated:
                    assert word == int(prime)
                    assert x == 0 or x & (x-1) == 0
                if word != int(prime):
                    assert repeated
                    counts[name+" exception"] += 1
                if x%2 == 0:
                    assert word%32 == 0
        assert min(counts[name] for name in ("struck", "prime", "zero norm", "repeat")) > 0
        print("labels", start, stop, dict(counts))


def anchor_checks():
    primes = (7, 11, 13)
    period = prod(primes)
    counts = Counter()
    for length in (3, 5):
        for i in range(length):
            for steps in (37, period):
                # The anchor index y is fixed. Every slope with intercept
                # in the box remains possible at an interior anchor.
                width = 3*length*steps
                interior = 2*length*steps
                anchor = interior+(-interior)%period
                if anchor >= width:
                    anchor = next(y for y in range(interior, width)
                                  if gcd(1+30*y, period) == 1)
                assert gcd(1+30*anchor, period) == 1
                assert all(0 <= anchor-i*(2*t+1) < width for t in range(steps))
                others = [j for j in range(length) if j != i]
                for m in (1, 2):
                    ideal = prod(F(p-m, p) for p in primes)
                    for subset in combinations(others, m):
                        hits = 0
                        for t in range(steps):
                            live = all(gcd(1+30*(anchor+(j-i)*(1+2*t)), period) == 1
                                       for j in subset)
                            hits += live
                        observed = F(hits, steps)
                        if steps == period:
                            assert observed == ideal
                            counts["full moments"] += 1
                        else:
                            assert abs(observed-ideal) <= F((1+m)**len(primes)-1, steps)
                            counts["finite differences"] += observed != ideal
                if i:
                    # Losing slopes at a clipped endpoint must be charged.
                    assert sum(0 <= i-i*(2*t+1) < width for t in range(steps)) == 1
                    counts["clipped"] += 1
    assert all(counts.values())
    print("anchors", dict(counts))


def rotation_checks():
    counts = Counter()
    for length in range(1, 9):
        for mask in range(1 << length):
            live = [j for j in range(length) if mask >> j & 1]
            size = len(live)
            if not size:
                counts["empty"] += 1
                continue
            for c in (1, 2):
                selected = Counter()
                for start in range(size):
                    ranks = (live[start:]+live[:start])[:3*c]
                    selected.update(ranks)
                    tags = [1+j%3 for j in range(len(ranks))]
                    for flags in product(range(2), repeat=len(ranks)):
                        word = sum(f*t for f, t in zip(flags, tags))%4
                        nominees = [i for i, t in enumerate(tags) if t == word]
                        assert len(nominees) <= c
                        if sum(flags) == 1:
                            assert flags.index(1) in nominees
                            counts["sole"] += 1
                        if sum(flags) > 1:
                            counts["cancel"] += not word
                            counts["spurious"] += bool(nominees) and not any(flags[i] for i in nominees)
                assert all(selected[j] == min(size, 3*c) for j in live)
                counts["rotations"] += size
    for length in range(1, 128):
        mapped = Counter(u*length//256 for u in range(256))
        assert sum(abs(mapped[j]*length-256) for j in range(length)) <= length**2
    for c in range(1, 9):
        for j in (0, 1022, 1023*c-1):
            tag = j%1023+1
            assert j in range(tag-1, 1023*c, 1023)
    assert min(counts[name] for name in ("cancel", "spurious", "sole", "empty")) > 0
    print("rotations", dict(counts))


@lru_cache(None)
def survival(b):
    if b == WHEEL:
        return ONE, ONE
    # Rosser and Schoenfeld on reciprocal Mertens products.
    base = ONE / (2*(WHEEL*D(2).ln())**2)
    end = ONE / (2*(b*D(2).ln())**2)
    ratio = D(WHEEL)/b
    return ratio*(1-base)/(1+end), ratio*(1+base)/(1-end)


def check_bounds():
    assert (D(LIMIT)/WHEEL).ln()+D(".01") < D("5.2")
    assert -survival(LIMIT)[0].ln() < D("5.2")
    assert D("10.4")**128/factorial(128) < EPS/2
    assert 128*(LIMIT+1)+8 < draw.SLOPE_BITS-121
    assert draw.V_BITS-120-1 >= caps.R+127
    assert caps.N*D(2)**-128 <= D(2)**-105
    assert draw.V_BITS-draw.SLOPE_BITS == 80


def inclusion(length, cap, b):
    if cap >= length:
        return ONE
    if b == WHEEL:
        return D(cap)/length
    low, high = survival(b)
    center = max(low, min(D(".5"), high))
    delta = (length-1)*(high+EPS)+1-cap
    variance = (length-1)*center*(1-center)+3*length**2*EPS
    return cap/(cap+(delta+(variance+delta**2).sqrt())/2)


@lru_cache(None)
def repeat(b, method):
    if method == "even":
        return D(0)
    assert caps.R+1-draw.SLOPE_BITS < -8192 and 60-draw.V_BITS < -8192
    endpoint = D(2)**-8192
    if method == "norm" and b < 60:
        return D(".000414")*(D(2)**-b+endpoint)+D(2)**-60+endpoint
    # Partial summation over the tail of prime squares.
    return (2*D("1.25506")-1)*D(2)**-b/(b*D(2).ln())+endpoint


def floor(g, c, b, method="norm", tags=1023):
    length = caps.N//g
    size = min(length, c*tags)
    keep = inclusion(length, size, b)
    # At baseline take just a fixed contiguous prefix. No random
    # selection or prime conditioning is needed for this control.
    exposed = size if b == WHEEL else length
    mean = size*caps.PL if b == WHEEL else length*(caps.PL-D(2)**-60)*keep
    pair = comb(exposed, 2)*draw.PADDING*caps.PU**2
    good = max(D(0), mean-2*pair)
    if good == 0:
        return D(-1)
    chance = good*(1-(1-good-pair)**g)/(good+pair)
    debit = caps.ERRORS+caps.PAD+draw.EXTRA+(c-1)*D(".002002")
    repeats = g*exposed*repeat(b, method)
    if method == "guard":
        repeats *= (exposed-1)*caps.PU*draw.PADDING
    debit += repeats+D(2)**-105
    return chance-debit


@lru_cache(None)
def price(g, c, mask):
    free, tape = draw.calendar(g, c, False)
    n = g*(caps.N//g)
    tape += 16*g*mask
    # Debit fresh seed generation at 1 GB/s, one additional read,
    # and a scan with rank list output, including compact indexing.
    packed = n*8+(n+7)//8+3*g
    free -= D(tape)/10**9+D(tape+packed)/TRANSPORT+n*PER_RANK
    return free, tape


@lru_cache(None)
def visits(b):
    if b == WHEEL:
        return 0, 0
    scale = D(2)**b/(b*D(2).ln())
    return int(scale)-PI_WHEEL, int(D("1.25506")*scale)+1-PI_WHEEL


def early(g, b):
    if b == WHEEL:
        return D(0)
    count = PRIME_COUNTS[b]-PI_WHEEL if b in PRIME_COUNTS else visits(b)[1]
    batches = (count+65535)//65536
    _, tape = price(g, 1, True)
    return g+batches*(D("8.015529")+(2*g+1)*65536*D(".000009622")+D(tape)/TRANSPORT)


def cutoff(g, c, method):
    for b in range(WHEEL, 81):
        if floor(g, c, b, method) >= D(".5"):
            return b
    lo, hi = 80, LIMIT
    if floor(g, c, hi, method) < D(".5"):
        return None
    while hi-lo > 1:
        mid = (lo+hi)//2
        if floor(g, c, mid, method) >= D(".5"):
            hi = mid
        else:
            lo = mid
    assert floor(g, c, hi-1, method) < D(".5")
    return hi


def report(g, c, b, method="norm"):
    free, tape = price(g, c, b > WHEEL)
    n = g*min(c*1023, caps.N//g)
    low, high = visits(b)
    cost = high*g*D("1e-6")
    print("case", method, g, c, b, "length", caps.N//g, "retained", n,
          "keep", f"{inclusion(caps.N//g, c*1023, b):.8f}",
          "net", f"{floor(g, c, b, method):.11f}",
          "prior", "-" if b == WHEEL else f"{floor(g, c, b-1, method):.11f}",
          "free", f"{free:.4f}", "bytes", tape,
          "sec/kept", f"{free/n:.8f}", "visit ns max",
          "-" if not low else f"{free*10**9/(g*low):.4e}",
          "at 1000ns", f"{free-cost:.8g}")


def fixed():
    for g in (192, 256):
        for c in (1, 4, 8):
            b = cutoff(g, c, "norm")
            report(g, c, b)
        print("20-bit", g, floor(g, 1, WHEEL, "even", 2**19), price(g, 1, False))


def grid():
    # Every quota and affordable panel count at b=25,26,... .
    # Record the first passing depth for every global price check.
    eligible = [(g, c) for c in range(1, 9) for g in range(16, 2200)
                if price(g, c, False)[0] > 0]
    assert price(2200, 1, False)[0] < 0
    for method in ("norm", "divisor", "guard"):
        tags = 992 if method == "guard" else 1023
        queries = {(slack, ns) for slack in (0, 10**6) for ns in (-1, 0, 1, 10, 100, 1000)}
        for b in range(WHEEL, 81):
            for_case = []
            for g, c in eligible:
                net = floor(g, c, b, method, tags)
                if net >= D(".5"):
                    free, _ = price(g, c, b > WHEEL)
                    for_case.append((free, g, c, net))
            if b == WHEEL:
                print(method, "no mask", len(for_case), "best net",
                      max((floor(g, c, b, method, tags), g, c) for g, c in eligible))
            for slack, ns in sorted(queries):
                rows = [(free-(early(g, b) if ns == -1 else g*visits(b)[1]*ns*D("1e-9")), g, c)
                        for free, g, c, net in for_case]
                if rows and max(rows)[0] >= slack:
                    cash, g, c = max(rows)
                    print("first", method, slack, ns, "b g c", b, g, c, f"{cash:.3f}")
                    if ns == -1:
                        print("wide budget", method, b, g, c, "retained", g*c*tags,
                              "net", f"{floor(g, c, b, method, tags):.12f}",
                              "prev g", f"{floor(g-1, c, b, method, tags):.12f}",
                              "early", f"{early(g, b):.6f}", "per rank", f"{cash/(g*c*tags):.9f}")
                    if ns == 0 and method != "guard":
                        report(g, c, b, method)
                    queries.remove((slack, ns))
            if not queries:
                break
        assert not queries
    print("universal no mask", max((floor(g, c, WHEEL, "even", 127), g, c)
                                    for g, c in eligible))


def least_cap(g, b):
    lo, hi = 0, caps.N//g
    if floor(g, 1, b, "norm", hi) < D(".5"):
        return None
    while hi-lo > 1:
        mid = (lo+hi)//2
        if floor(g, 1, b, "norm", mid) >= D(".5"):
            hi = mid
        else:
            lo = mid
    return hi


def quote(g, b, k):
    free, _ = price(g, 1, b > WHEEL)
    cash = free-early(g, b)
    return cash/(g*k), g, b, k, cash


def compare():
    g, b, k = 1204, 27, 4092
    single = quote(g, b, k)
    print("12-bit control", single, "floor", floor(g, 1, b, "norm", k),
          "extra product break-even", 3*(draw.PRIMARY+1)/(g*k))
    best = {}
    for g in (*range(16, 257), 384, 512):
        for b in range(WHEEL, 41):
            free, _ = price(g, 1, b > WHEEL)
            if free <= early(g, b):
                continue
            k = least_cap(g, b)
            if k is not None:
                cost = quote(g, b, k)
                best[b] = max(cost, best.get(b, cost))
    for b in sorted(best):
        rate, g, _, k, cash = best[b]
        print("20-bit proof", b, g, k, "ranks", g*k, "free", f"{cash:.3f}",
              "per rank", f"{rate:.7f}", "early", f"{early(g, b):.3f}")
    baseline = best[WHEEL]
    chosen = max(best.values())
    rate, g, b, k, cash = chosen
    low, high = visits(b)
    print("selected", caps.N//g, "raw", g*(caps.N//g), "visits", low, high,
          "batches", (high+65535)//65536, "S", *map(float, survival(b)),
          "keep", f"{inclusion(caps.N//g, k, b):.10f}")
    matched = quote(g, WHEEL, least_cap(g, WHEEL))
    for row in (baseline, matched, chosen):
        price_per, panels, depth, count, cash_left = row
        net = floor(panels, 1, depth, "norm", count)
        prior = floor(panels, 1, depth, "norm", count-1)
        assert prior < D(".5") <= net
        print("price", panels, depth, count, "floor", f"{net:.12f}", "prior", f"{prior:.12f}",
              "per rank", f"{price_per:.9f}", "cash", f"{cash_left:.6f}",
              "seed", price(panels, 1, depth > WHEEL)[1])
    for price_per, panels, depth, count, cash_left in (matched, baseline):
        diff = panels*count-g*k
        assert diff > 0
        print("break-even", panels, f"{(cash_left-cash)/diff:.9f}",
              "saved", f"{cash-price_per*g*k:.4f}",
              "fraction", f"{(cash-price_per*g*k)/caps.YEAR:.9f}")


def recurrence(g, c, b, k):
    # Alternate computation for the lower bound, including the finite
    # endpoint padding. Consume the full fixed quota on the first hit.
    length = caps.N//g
    if b == WHEEL:
        mu = k*caps.PL
        length = k
    else:
        mu = length*(caps.PL-D(2)**-60)*inclusion(length, k, b)
    upper = length*(length-1)*caps.PU**2*draw.PADDING/2
    chance = D(0)
    for _ in range(g):
        chance = mu-2*upper+(1-mu+upper)*chance
    chance -= caps.ERRORS+caps.PAD+draw.EXTRA+(c-1)*D(".002002")
    chance -= g*length*repeat(b, "norm")+D(2)**-105
    assert k%c == 0
    assert abs(chance-floor(g, c, b, "norm", k//c)) < D("1e-56")


if __name__ == "__main__":
    polynomial_checks()
    check_bounds()
    labels()
    anchor_checks()
    rotation_checks()
    fixed()
    grid()
    compare()
    for panels, quota, bits, count in ((1294, 4, 25, 4092), (1204, 4, 27, 4092),
                                        (35, 1, 34, 115372), (35, 1, 25, 150871)):
        recurrence(panels, quota, bits, count)
