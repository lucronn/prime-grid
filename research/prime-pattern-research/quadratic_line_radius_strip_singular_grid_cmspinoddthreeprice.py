"""Three-selected schedules, terminal wheels, and two integer half-trace paths."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, exp, isqrt, log

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_cmbulk import wheel_moment
from quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice import (
    B, D_BITS, HEIGHT, K, M, RATES, U, W,
)


BITS = 36
DELTA = 13400
LAGS = range(19, 23)
DEBIT = F(2, 1000)+F(1, 1 << 256)


def population():
    assert D_BITS > 2*W+7 and 3*(D_BITS-1) > HEIGHT
    assert max(D_BITS//2-U, 2*W+7-D_BITS, U+1-D_BITS)+2 < -2*745300
    counts = {}
    for lag in LAGS:
        step = 1 << (lag+1)
        edge = isqrt(8*step*step)
        assert (F(edge, step)+F(1, 1 << 60))**2+F(1, 1 << 22) < 2*(2-F(1, 1 << 75))**2
        assert (F(edge+1, step)-F(1, 1 << 60))**2 > 8
        for gap, width in ((4, 182), (5, 363)):
            assert ceil(F(2*edge+1, 1 << (lag-gap))) == width
        stride = pow(2, K-lag-1, 3)
        classes = [i for i in range(3) if (1+i*stride) % 3]
        assert len(classes) == 2
        counts[lag] = sum((edge-i)//3-(-edge-1-i)//3 for i in classes)
        assert counts[lag] == 2*edge+1-(edge+1)//3-(edge-1)//3-1
    print("Three-selected counts", counts)
    return counts


def terminal():
    high = 2048*DELTA
    assert high < HEIGHT-25
    assert (2/(BITS*log(2))+log(DELTA/BITS))/(40*log(2)) < 1
    assert 20*44/DELTA+1+1/DELTA < 8
    assert -M+2*high+2*(20*2.77+log(high/BITS)+.002)/log(2) < -113326
    assert U > 2048*BITS+2048
    assert 17*((BITS-20)*log(2)+34/(B-34)) < 272
    assert exp(289/(B-34)+(K+2)/(BITS*(2**BITS-2))) < 1.00229
    assert 2**17*comb(242, 17) < 1 << 120
    scale = max(F(r-33, comb(r, 17)) for r in range(34, 243))
    assert scale == max(F(r-33, comb(r, 17)) for r in range(34, 123))
    assert all(F(r, comb(r, 17)) < scale for r in range(220, 243))
    losses = {}
    for gap, length, phases in ((4, 182, (2,)), (5, 363, (1, 2))):
        shapes = [tuple(i for i in range(length) if i % 3 != h) for h in phases]
        for raw, hole in product((length-1, length), range(3)):
            slots = [i for i in range(raw) if i % 3 != hole]
            assert any(all(i+shift in row for i in slots)
                       for row in shapes for shift in (-1, 0, 1))
        moments = [wheel_moment(row, gap, 17, 503) for row in shapes]
        loss = max(moments)*scale*(1 << (22-gap))*F(2998, 1000*BITS)**17
        losses[gap] = loss*F(1002*BITS, 540*high)*F(10023, 10000)
        print("Gap, moments and lag-22 six-question debit",
              gap, list(map(float, moments)), float(losses[gap]))
    return losses


def schedule(counts, losses, seven, budget):
    best = F(0)
    plan = []
    for q in range(19, budget+1):
        options = [(best, plan)]
        for lag, gap, terminal_calls in product(LAGS, losses, (5, 6)):
            needed = lag-gap+terminal_calls
            if needed > q:
                continue
            value, suffix = (best, plan) if needed < q else (F(0), [])
            n = counts[lag]
            first = F(95*36999*n, 100*10000*HEIGHT)/F(693147181, 10**9)
            upper = F(37003, 10000*99999999)/F(2302585092, 10**9)
            second = F(105, 100)*upper**2*(n*n+3*n/F(665848, 10**7)**2)*(1+F(3, 10**12))
            penalty = n*RATES[seven]
            recovery = F(1) if terminal_calls == 6 else F(40, 49)
            assert first > second and 4*value <= 3*recovery
            assert 1-(first-second)-penalty > 0
            loss = losses[gap]/(1 << (22-lag))
            if terminal_calls == 5:
                loss *= F(22, 21)
            score = value+(recovery-value)*(first-second)-max(value, recovery-value)*penalty
            options.append((score-loss-F(1, 1 << 490), [(lag, gap, terminal_calls)]+suffix))
        previous = best
        best, plan = max(options, key=lambda row: row[0])
    assert previous-DEBIT < F(1, 2) < best-DEBIT
    assert all(min(i+1, len(plan)-1)+lag-gap+calls <= budget
               for i, (lag, gap, calls) in enumerate(plan))
    print("Seven, answers, previous floor, floor, slots and plan", seven, budget,
          float(previous-DEBIT), float(best-DEBIT), sum(counts[a] for a, _, _ in plan), plan)


def half_trace(n, c, d, replay):
    left, right = 2, -7 if replay else 7
    for bit in bin(c)[3:]:
        side = left if bit == "0" else right
        if replay:
            even = (1-2*side*side) % n
            odd = ((right+left)**2+1) % n
        else:
            even = (2*side*side-1) % n
            odd = ((right-left)**2+1) % n
        left, right = (even, odd) if bit == "0" else (odd, even)
    residue = -2*left if replay else 2*left
    for _ in range(d-2):
        residue = (2-residue**2 if replay else residue**2-2) % n
    return residue


def check_proofs(widths):
    stats = Counter()
    for width, lag, u, v in product(widths, (2, 3), (0, 1, 3), (0, 1)):
        d = 2*width+10
        k = width+d
        y = ((1 << (k-d//2+1))-105*u) << (d//2)
        origin = 1+((27+90*v) << (d-1))
        stride = 1 << (k-lag-1)
        edge = isqrt(2*y*y)
        for i in range(-((edge+origin)//stride), (edge-origin)//stride+1):
            x = origin+stride*i
            n = 2*y*y-x*x
            c = (n+1) >> d
            modulus = 1 << d
            assert n == c*modulus-1 and c % 2 and n % 8 == 7
            assert n % 3 and (n % 3 == 1) == bool(x % 3)
            assert fmpz(3).jacobi(n) == (-1 if x % 3 else 1)
            stats["raw"] += 1
            if min(c % modulus, -c % modulus) <= (c-1)//(modulus-1):
                stats["distance"] += 1
                continue
            prime = bool(fmpz(n).is_prime())
            if x % 3 == 0:
                stats["excluded"] += 1
                stats["excluded primes"] += prime
                if prime:
                    assert half_trace(n, c, d, False) != 0
                continue
            a = half_trace(n, c, d, False)
            b = half_trace(n, c, d, True)
            assert (a+b) % n == 0 and (a == 0) == prime
            stats["retained"] += 1
            stats["primes"] += prime
            stats["negative"] += x < 0
            stats["struck at seven"] += n % 7 == 0
    print("Proof widths and counts", widths, dict(stats))


def prices():
    p = HEIGHT-D_BITS-1
    z = D_BITS-2
    squares = 4*p+2*z
    active = ceil(2**(BITS-7)+(2**(BITS-1)+4.144*2**(BITS/2))/((BITS-5)*log(2)))
    sieve = (active*52e-6+1e-8*2**(BITS-1)+5e-8*(2*active+363*2.77)+1)/86400
    for name, linear in (("scaled", 8*p+2*z+16), ("explicit halves", 10*p+2*z+16)):
        proof = [(squares*.0066899224+linear*rate)*HEIGHT/332192847/86400
                 for rate in (.001, 0.)]
        days = [365-75-1/24-sieve-cost for cost in proof]
        print(name, squares, linear, proof, sieve, [d/28 for d in days], [d/25 for d in days])


if __name__ == "__main__":
    populations = population()
    wheels = terminal()
    schedule(populations, wheels, False, 28)
    schedule(populations, wheels, True, 25)
    check_proofs((7, 8))
    check_proofs((9, 10))
    prices()
