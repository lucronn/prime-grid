"""Exact per-lane height cuts and a matched TF17 calendar for recoded squares."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from io import StringIO
from math import gcd, lcm, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import prime_norm_window_wheel_signedfold as signed
from prime_norm_window_wheel_narrowfold import R, exact_root, old
from prime_norm_window_wheel_randomcarry import CONTROL, END, SHORT, cycle


BAND = 4096
LAST = 483
RATE = D(320_000_000_000)
BUDGET = 80
UNIT = 1 << 15


def factors(n):
    remaining = n
    result = []
    for p in signed.line.TRIAL:
        if p*p > remaining:
            break
        while remaining % p == 0:
            result.append(p)
            remaining //= p
    if remaining > 1:
        result.append(remaining)
    return result


def moments():
    counts = Counter()
    for n in range(2, 41):
        for r in range(3*n, 5*n):
            e = [(i*r+n-1)//n for i in range(2*n+1)]
            for site in range(n):
                weights = []
                for j in range(n):
                    k = (site-j) % n
                    weights.append(1 << (e[j+1]+e[k+1]-e[j+k]-2))
                first = sum(weights)
                second = sum(q*q for q in weights)
                assert len(set(weights)) <= 2 and max(weights) <= 2*min(weights)
                assert 8*n*second <= 9*first**2
                counts["sites"] += 1
                counts["uniform fails"] += n*second > first**2
                counts["tight"] += 8*n*second == 9*first**2
    print("moment checks", dict(counts))


def terms(n, u):
    eps = F(1, 64)
    inv = F(1, 2**52)
    rho = F(2, n)
    mean = 4*eps**2+8*rho+4*(2*inv+inv**2)
    half = 8*BUDGET*rho*(1+eps**2)/3
    variance = 4*BUDGET*F(9, 8*n)*(1+16*eps**2)*F(u*u+2, (u+2)**2)
    return mean+half, half**2+variance


def decimal(x):
    return D(x.numerator)/x.denominator


def load(n, r, u):
    bias, radicand = terms(n, u)
    return cycle(n, 2*r)*(u+2)*(decimal(bias)+decimal(radicand).sqrt())


def last_valid(n, u, capacity):
    # Clear the positive square-root term to certify a cut by integer arithmetic.
    bias, radicand = terms(n, u)
    def fits(r):
        gap = F(capacity, (u+2)*cycle(n, 2*r))-bias
        return gap > 0 and gap*gap > radicand

    lo, hi = R-1, END+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if fits(mid):
            lo = mid
        else:
            hi = mid
    if lo >= R:
        assert load(n, lo, u) < capacity
    if hi <= END:
        assert load(n, hi, u) >= capacity
    return lo


def pool(n):
    order = lcm(165, n//(n & -n)) << 33
    assert order % (2*n) == 0
    divisors = sorted(set(factors(order)))
    start = 2**64//order
    result = []
    for j in range(start, max(start-4096, 0), -1):
        p = j*order-1
        if pow(2, p-1, p) != 1:
            continue
        root = exact_root(p, order, divisors)
        assert (2**33-1)**2 > p and gcd(n, (p-1)//2) == 1
        eta = old.power(root, order//(2*n), p)
        assert old.power(eta, n, p) == (p-1, 0)
        for q in set(factors(n)):
            assert old.power(eta, 2*n//q, p) != old.ONE
        result.append((p, eta))
        if len(result) == 32:
            break
    return result


def twists(n, u, end, group):
    count = 0
    for p, eta in group:
        inv = pow(n, -1, (p-1)//2)
        for sign in (-1, 1):
            for t in old.split(p, sign*u):
                assert (t*t+sign*u*t+1) % p == 0
                for r in {R, end}:
                    y = t*pow(2, -r, p) % p
                    negative = pow(y, (p-1)//2, p) != 1
                    a = pow(-y if negative else y, inv, p)
                    h = old.mul((a, 0), eta if negative else old.ONE, p)
                    assert old.power(h, n, p) == (y, 0)
                    count += 1
    return count


def certify(widths, menu):
    cuts = {}
    channels = 0
    assert R//SHORT == 52 and END//min(menu) < 58
    assert 6*(2**128+2**68)+2**80+2**57 < 2**132
    assert 111*2**80+2**38+2**58 < 2**90
    for n in menu:
        fields = pool(n)
        limits = {}
        misses = 0
        largest = (D(0), 0)
        least = D(1)
        for u, length in widths.items():
            last = R+length-1
            pair = [(p, eta) for p, eta in fields if old.split(p, u)][:2]
            if len(pair) != 2:
                misses += 1
                limits[u] = R-1
                continue
            capacity = prod(p for p, _ in pair)
            least = min(least, D(capacity)/2**128)
            largest = max(largest, (load(n, last, u)/capacity, u))
            end = min(last, last_valid(n, u, capacity))
            if end >= R:
                channels += twists(n, u, end, pair)
            limits[u] = end
        cuts[n] = limits
        print("width, C, fields, missing, eligible lanes, min Q fraction, max old load, U",
              n/UNIT, additions(n), len(fields), misses, sum(v >= R for v in limits.values()),
              round(float(least), 8), round(float(largest[0]), 8), largest[1])
    print("twists", channels)
    print("90 minimum load at ideal Q", load(90*UNIT, R, 3)/2**128)
    assert all(cuts[95*UNIT][u] == R+w-1 for u, w in widths.items())
    return cuts


def census(widths):
    with redirect_stdout(StringIO()):
        orders = signed.order_hits()
    lines = [f"{widths.get(u, 0)} {widths.get(u, 0)}" for u in signed.line.MULTIPLIERS]
    lines += [str(len(orders))]+[f"{u} {period} {j}" for u, period, j in orders]
    with TemporaryDirectory() as directory:
        binary = Path(directory)/"lanes"
        run(["cc", "-O3", "-std=c11", "-Wall", "-Wextra", "-Werror",
             str(Path(__file__).with_suffix(".c")), "-o", str(binary)], check=True)
        result = run([str(binary)], input="\n".join(lines)+"\n", text=True,
                     capture_output=True, check=True, timeout=12)
    print(result.stderr.strip())
    rows = {}
    for line in result.stdout.splitlines():
        lane, *counts = map(int, line.split())
        assert lane not in rows and len(counts) == (widths[abs(lane)]+BAND-1)//BAND
        assert all(0 <= count <= BAND for count in counts)
        rows[lane] = counts
    assert len(rows) == 2*len(widths)
    assert sum(sum(v) for v in rows.values()) == 11_152_124
    return rows


def additions(n):
    return sum(p-1 for p in factors(n))


def calendar(widths, rows, menus, cuts):
    totals = {name: Counter() for name in menus}
    powers = {name: Counter() for name in menus}
    misses = D(1)
    primary = negative = squares = 0
    for index in range(LAST+1):
        r = R+(index+1)*BAND-1
        size = 0
        for lane, bins in rows.items():
            if index >= len(bins) or not bins[index]:
                continue
            u = abs(lane)
            count = bins[index]
            size += count
            primary += count
            negative += count if lane < 0 else 0
            work = (2*r-1)*count
            squares += work
            high = min(r, R+widths[u]-1)
            for name, menu in menus.items():
                n = next(n for n in menu if cuts[n][u] >= high)
                totals[name][n] += work
                powers[name][n] += count
        previous = 1-misses-D(".002002")
        misses *= (1-17*signed.EULER/(2*r+1))**size
    assert (primary, negative, squares) == (7_690_190, 3_905_883, 2_567_686_879_025_350)
    debit = 2**78*D(-BUDGET).exp()
    score = 1-misses-D(".002002")-debit
    assert previous < D(".5") <= score
    print("debit, final score", debit, score)
    raw = 2*sum(widths.values())
    price = signed.line.PRICE*128/(9*2**20*92)
    year = signed.line.YEAR
    fixed = D(1000)+D(raw)/1000+D(4**17)/4_000_000+20+75*86400
    fixed += D(8*(raw+primary))/RATE+primary+1
    fixed += D(primary-negative)*D(".018")+D(negative)*D(".090")+D(".135")
    fixed += (2*r-1)*price*2*CONTROL
    baseline = fixed+2*CONTROL*price*squares
    ref = fixed+1+2*SHORT/RATE+squares*(2*SHORT*price+SHORT/RATE)
    additions_by_n = {n: additions(n) for n in cuts}
    for name, usage in totals.items():
        assert sum(usage.values()) == squares
        assert sum(powers[name].values()) == primary
        span = sum(n*steps for n, steps in usage.items())
        weighted = sum(n*steps*additions_by_n[n] for n, steps in usage.items())
        setup = 1+2*D(5*max(usage))/4/RATE
        reads = D(5*span)/4/RATE
        total = fixed+setup+2*price*span+reads
        stage_delta = 2*price*(D(weighted)/additions(SHORT)-span)
        transpose = D(64*span)/RATE
        threshold = (ref-total)/stage_delta if stage_delta else None
        print("usage", name, {n/UNIT: v for n, v in sorted(powers[name].items())})
        print("mean units, years, savings %, ratio, vs old/ref us, mixed crossover %",
              *(round(float(v), 6) for v in
                (D(span)/squares/UNIT, total/year, 100*(1-total/baseline), baseline/total,
                 (baseline-total)*10**6/squares, (ref-total)*10**6/squares,
                 100*threshold if threshold is not None else 0)))
        print("years plus transpose, plus 100 s per primary, direct-add ratio",
              float((total+transpose)/year), float((total+100*primary)/year),
              weighted/(SHORT*squares*additions(SHORT)))
    # Allow the four-bit fallback at each lane and bin when its price is better.
    for alpha in (D(0), D(".01"), D(".05"), D(".1"), D(".25")):
        total = fixed+1+2*D(5*SHORT)/4/RATE
        use = Counter()
        for lane, bins in rows.items():
            u = abs(lane)
            choices = [(2*SHORT*price+SHORT/RATE, SHORT, END)]
            for n in cuts:
                factor = 1+alpha*(D(additions_by_n[n])/additions(SHORT)-1)
                cost = 2*price*n*factor+D(5*n)/4/RATE
                choices.append((cost, n, cuts[n][u]))
            for index, count in enumerate(bins[:LAST+1]):
                r = R+(index+1)*BAND-1
                high = min(r, R+widths[u]-1)
                cost, n = min((cost, n) for cost, n, end in choices if end >= high)
                use[n] += count
                total += cost*count*(2*r-1)
        assert sum(use.values()) == primary
        print("adaptive share, years, savings vs 6M %, old width choices", alpha,
              round(float(total/year), 5), round(float(100*(1-total/ref)), 6), use[SHORT])


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 48
        moments()
        integer = [w*UNIT for w in range(90, 97)]
        smooth = [i*UNIT//8 for i in range(720, 769) if max(factors(i)) <= 7]
        full = sorted(set(integer+smooth))
        menus = {"fixed": [95*UNIT], "integer": integer, "smooth": smooth, "both": full}
        with redirect_stdout(StringIO()):
            widths = signed.panels()[0][0]
        cuts = certify(widths, full)
        calendar(widths, census(widths), menus, cuts)
