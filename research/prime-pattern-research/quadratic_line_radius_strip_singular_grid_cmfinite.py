"""A distinguished prime in an overloaded bin on a longer start interval."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, exp, isqrt, log, pi, prod, sqrt

from quadratic_line_radius_strip_singular_grid_cmcapacity import H, K, PLANS, UPPER, shapes
from quadratic_line_radius_strip_singular_grid_cmbulk import local_masks, local_roots

WIDTH = 3_200_000
LEVEL = WIDTH//2-512
LOW_BITS = 32768
P36 = F(83268, 10**6)
ORDER = 14
GAP = 4
LIMIT = 1009


def geometry():
    d = K-WIDTH
    assert d > 2*WIDTH+7 and H == 2*K+3 and pow(2, H, 5) == 3
    off = next(u for u in range(5) if (1+(9+18*u)*pow(2, d-1, 5)) % 5 == 0)
    assert 9+18*off < 90 and 90 < 2**7
    for lag in (20, 21, 22):
        j = isqrt(1 << (2*lag+5))
        lo = F(j, 2**(lag+1))+F(1, 2**60)
        hi = F(j+1, 2**(lag+1))-F(1, 2**60)
        assert lo**2 < 8 < hi**2 and 1-lo**2/8 > F(1, 1 << 25)
        assert H-25 > 99_999_999*log(10, 2)
    print("K, W, d, start bits, u0", K, WIDTH, d, WIDTH-75, off)


def transfer():
    error = 12*2.072/(8192*26*log(2))
    assert .115273116*26/36*exp(-error-2/(2**26-2)) > .0832
    assert .115274*26/36*exp(error) < P36
    assert 12.7+20+12*2.072/(256*log(2)) < 33
    assert (4/pi)/.0832 < 15.32
    assert log(1+sqrt(2))/sqrt(2)-2/(1 << 20) > .6232
    assert log(2) > .6931
    harmonic = F(6232, 10000)*F(6931, 10000)*(LEVEL-LOW_BITS-20)/2
    retained = 1-F(33*ORDER, LOW_BITS)
    factor = F(1532, 100)/(harmonic*retained)
    err_bits = 2*LEVEL-WIDTH+75+(2*2.77*ORDER+2*log(1+LEVEL*log(2)))/log(2)
    assert err_bits < -796
    print("Harmonic lower, retained, transfer, log2 error",
          float(harmonic), float(retained), float(factor), err_bits)
    return factor


def greedy(f, n, capacities, prime):
    """Maximize sum of f(n-X_u) with 0<=X_u<=c_u and sum of X_u=2n."""
    total = prime*f[n]
    remaining = 2*n
    for cap, repeat in capacities:
        count = min(repeat, remaining//cap)
        total -= count*(f[n]-f[n-cap])
        remaining -= count*cap
        if count < repeat:
            total -= f[n]-f[n-remaining]
            remaining = 0
            break
    assert not remaining
    return total


@cache
def wheel(slots, gap=GAP, order=ORDER, limit=LIMIT):
    """Bound one shape's factorial moment normalized to density P36."""
    assert gap in (4, 5) and 2*order < limit <= 65536
    prime_rows = local_roots(gap, limit)
    masks = [local_masks(slots, p, j) for p, j in prime_rows[:4]]
    assert [p for p, _ in prime_rows[:4]] == [7, 17, 23, 31]
    numerator = 0
    for initial in masks[0]:
        allowed = [x for k, x in enumerate(slots) if (initial >> k) & 1]
        hist = Counter((initial & a & b & c).bit_count() for a, b, c in product(*masks[1:]))
        f = [comb(n, order) for n in range(max(hist)+1)]
        for p, jump in prime_rows[4:][::-1]:
            counts = Counter(i % p for x in allowed for i in (x, x-jump))
            capacities = sorted(Counter(counts.values()).items(), reverse=True)
            assert capacities[0][0] <= order
            assert all(f[i]+f[i+2] >= 2*f[i+1] for i in range(len(f)-2))
            f = [0]*order+[greedy(f, n, capacities, p) for n in range(order, len(f))]
        numerator += sum(f[n]*count for n, count in hist.items())
    avg = F(numerator, prod(p for p, _ in prime_rows))
    density = prod(F(p-2, p) for p, _ in prime_rows)
    assert (slots[-1]-slots[0])**2 < 1 << (2*gap+7) < limit**2
    edge = 1+F(1, limit-2*order)
    return avg*(P36/density)**order*edge**comb(order, 2)


def scaled_moment(lag, cap, density=P36, gap=GAP, order=ORDER, limit=LIMIT):
    """Complete-wheel overflow bound before the distinguished-slot transfer."""
    assert order <= cap+1
    bins = shapes(lag, lag-gap)
    scale = max(F(r-cap, comb(r, order)) for r in range(cap+1, max(map(len, bins))+1))
    moment = sum(num*wheel(row, gap, order, limit) for row, num in bins.items())
    return scale*moment*(density/P36)**order


def controls():
    """Check signed mask counts, greedy interpolation and a deep flagged slot."""
    checks = 0
    for gap in (2, 3, 4):
        rows = local_roots(gap, 31)
        slots = tuple(range(-9, 10))
        masks = [local_masks(slots, p, j) for p, j in rows]
        practical = Counter(a & b for a, b in product(*masks[:2]))
        deep = [a & b for a, b in product(*masks[2:])]
        assert sum(practical.values()) == 7*17 and len(deep) == 23*31
        order, k = 4, 10
        scale = max(F(r-k, comb(r, order)) for r in range(k+1, len(slots)+1))
        averaged = F(0)
        raw = flagged = exact = 0
        for alive, repeat in practical.items():
            n = alive.bit_count()
            f = [comb(i, order) for i in range(len(slots)+1)]
            caps = Counter(len(slots)-m.bit_count() for m in masks[2])
            assert max(caps) <= order and n >= order
            capacities = sorted(caps.items(), reverse=True)
            assert sum(f[(alive & m).bit_count()] for m in masks[2]) <= greedy(f, n, capacities, 23)
            z = sum((alive & m).bit_count() for m in deep)
            averaged += repeat*z*F(max(n-k, 0), n)
            raw += repeat*len(deep)*max(n-k, 0)
            flagged += repeat*z*comb(n-1, order-1)
            exact += repeat*comb(n, order)*21*29
            checks += repeat*len(deep)
        assert flagged == order*exact and 0 < averaged <= scale*exact and averaged < raw
    print("Full-period distinguished-slot checks", checks)


def schedule():
    factor = transfer()
    weights = 1.
    fixed = scaled = -.002
    loss = 0.
    for index, lag in enumerate(PLANS[1]):
        gap = -1 if not index else GAP
        depth = lag-gap
        cap = (4, 33, 20, 20, 20, 20)[index]
        assert min(index+1, 5)+depth+(2 if not index else 6 if index == 1 else 5) == 26
        bins = shapes(lag, depth)
        n = sum(len(row)*num for row, num in bins.items())
        p = .95*3.6999*n/(H*log(2))-1.05*UPPER**2*(n*n+3*n/.0665848**2)*(1+3e-12)
        charge = F(0)
        if index:
            max_size = max(map(len, bins))
            scale = max(F(r-cap, comb(r, ORDER)) for r in range(cap+1, max_size+1))
            bound = scaled_moment(lag, cap)
            tuples = sum(num*comb(len(row), ORDER) for row, num in bins.items())
            assert scale*tuples < 1 << 96
            charge = bound*factor+F(1, 1 << 700)
            iid = sum(num*comb(len(row), ORDER)*P36**ORDER for row, num in bins.items())
            print("Lag, cap, count, scaled moment, iid, loss",
                  lag, cap, n, float(bound), float(scale*iid), float(charge))
        else:
            assert max(map(len, bins)) <= cap
        fixed += weights*(p-.04)
        scaled += weights*(p-.04*n/21090281)
        loss += weights*float(charge)
        weights *= 1-p
    print("Pre-charge, loss, floors", fixed, scaled, loss, fixed-loss, scaled-loss)
    assert scaled-loss > .50 and fixed-loss > .50


def prices():
    assert 2**26+(2**35+4.144*2**18)/(28*log(2)) < 1.85e9
    sieve = (1.85e9*4e-6+1e-8*2**35+5e-8*(2*1.85e9+182*2.77)+1)/86400
    for linear in (0., .001):
        proof = 2*((H+7*WIDTH+13)*.0066899224+(H+19*WIDTH+38)*linear)/86400
        print("Sieve days, proof pair, days per parity", sieve, proof, (365-75-sieve-proof)/26)


if __name__ == "__main__":
    geometry()
    controls()
    schedule()
    prices()
