"""Finite-start bound by harmonic Poisson jumps. No production-size powers."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import ceil, comb, exp, factorial, fsum, isqrt, log

from quadratic_line_radius_strip_singular_grid_cmcapacity import H, K, PLANS, UPPER, shapes
from quadratic_line_radius_strip_singular_grid_cmbulk import wheel_moment
from quadratic_line_radius_strip_singular_grid_cmfinite import scaled_moment

M = 2048
SLACK = 1024
ORDERS = {38: 17, 39: 17, 40: 17, 41: 19, 42: 19, 43: 19}


def poisson():
    harmonic = fsum(1/i for i in range(1, M+1))
    assert harmonic < 8.203
    theta = 12*2.072/(8192*26*log(2))
    assert .115274*26*exp(theta) < 2.998
    assert 12.7+27+12*2.072/(256*log(2)) < 44
    assert (1/(36*log(2))+log(1024/36)+1/(1024*log(2)))/(40*log(2)) < 1
    assert 20*44/128+1+1/128 < 8
    assert exp((1/(36*log(2))+2/(36*log(2))**2)/40) < 1.002
    assert (1+2/(128*log(2)))/(40*log(2))+2*128/(2**128-2) < .04
    assert .04/128 < 1/(M+1)
    assert 75-SLACK+2*(20*2.77+log(M*1024/36)+.002)/log(2) < -740
    small = exp(40-8)*(8/40)**40
    large = exp(30-8.203)*(8.203/30)**30
    floor = (M-69)*exp(-8.203)-small-large
    assert floor > .54
    print("Harmonic sum, small tail, large tail, lower bound", harmonic, small, large, floor)

    # Direct coefficient convolution, independent of the exponential identity.
    for n in (4, 9, 13):
        row = [F(1)]+[F(0)]*(n+1)
        for i in range(1, n+1):
            row = [sum(row[j-i*k]*F(1, i**k*factorial(k)) for k in range(j//i+1))
                   for j in range(n+2)]
        assert all(x == 1 for x in row[:-1]) and row[-1] == F(n, n+1)


def miniature():
    """Enumerate tiny signed populations including actual primes and finite starts."""
    total = primes = bins = 0
    omitted = deep = moment = F(0)
    order, cap = 4, 10
    for k in (9, 10, 12, 13):
        center = 1 << (2*k+3)
        stride = 1 << (k-4)
        for w in range(25, stride, 40):
            slots = [(j, center-(w+j*stride)**2) for j in range(-46, 46)]
            slots = [(j, n) for j, n in slots if n > 0 and n % 5 in (2, 3)]
            assert min(n for _, n in slots) > 43
            for parity in (0, 1):
                row = [n for j, n in slots if j % 2 == parity]
                alive = [n for n in row if n%7 and n%17]
                genuine = [n for n in alive if all(n%p for p in range(3, isqrt(n)+1, 2))]
                flags = [n for n in alive if n%23 and n%31 and n%41]
                assert set(genuine) <= set(flags)
                r = len(alive)
                assert r >= order
                cost = F(max(0, r-cap), r)
                upper = max(F(j-cap, comb(j, order)) for j in range(cap+1, len(row)+1))
                incidence = sum(sum(n in flags for n in sub) for sub in combinations(alive, order))
                assert incidence == len(flags)*comb(r-1, order-1)
                assert len(genuine)*cost <= len(flags)*cost <= upper*incidence/order
                total += len(row)
                bins += 1
                primes += len(genuine)
                omitted += len(genuine)*cost
                deep += len(flags)*cost
                moment += upper*incidence/order
    assert 0 < omitted < deep < moment
    print("Miniature slots, primes, bins, omitted / deep / moment", total, primes, bins,
          float(omitted), float(deep), float(moment))


@cache
def raw_moment(lag, gap, order):
    bins = shapes(lag, lag-gap)
    maximum = max(map(len, bins))
    scale = max(F(r-33, comb(r, order)) for r in range(34, maximum+1))
    assert maximum <= 219 and scale <= 1
    limit = 503 if gap == 4 else 1531
    return scale*sum(num*wheel_moment(row, gap, order, limit) for row, num in bins.items())


def sieve_days(bits):
    # Two active classes, small-prime split five bits below the cutoff.
    count = ceil(2**(bits-7)+(2**(bits-1)+4.144*2**(bits/2))/((bits-5)*log(2)))
    seconds = count*4e-6+1e-8*2**(bits-1)+5e-8*(2*count+363*2.77)+1
    return seconds/86400


def prices(width, bits):
    assert K-width >= 2*width+7
    primary = (H+7*width+13)*.0066899224
    linear = (H+19*width+38)*.001
    proofs = (2*primary/86400, 2*(primary+linear)/86400)
    return proofs, tuple((365-75-x-sieve_days(bits))/26 for x in proofs)


def plan(bits, delta, sharpen=False, show=False):
    level = M*delta
    width = 2*level+SLACK
    assert 128 <= delta <= 1024
    assert (1+27*pow(2, K-width-1, 5)) % 5 == 0
    fixed = scaled = -.002
    weight = 1.
    loss = 0.
    for i, lag in enumerate(PLANS[1]):
        gap = -1 if i == 0 else 4 if i == 1 else 5
        depth = lag-gap
        bins = shapes(lag, depth)
        assert min(i+1, 5)+depth+(2 if i == 0 else 6) == 26
        n = sum(len(row)*num for row, num in bins.items())
        p = .95*3.6999*n/(H*log(2))-1.05*UPPER**2*(n*n+3*n/.0665848**2)*(1+3e-12)
        fixed += weight*(p-.04)
        scaled += weight*(p-.04*n/21090281)
        if i:
            cutoff = 36 if i == 1 else bits
            order = 20 if i == 1 else ORDERS[cutoff]
            density = F(2998, 1000*cutoff)
            moment = raw_moment(lag, gap, order)*density**order
            if sharpen and i >= 2:
                greedy = scaled_moment(lag, 33, density, gap, order)
                assert greedy <= moment
                moment = greedy
            charge = moment*F(1002*cutoff, 540*level)+F(1, 1 << 500)
            loss += weight*float(charge)
            if show:
                print("Group, size, largest shape, wheel, loss",
                      i+1, n, max(map(len, bins)), float(moment), float(charge))
        else:
            assert max(map(len, bins)) == 4
        weight *= 1-p
    return loss, fixed-loss, scaled-loss


def compare(sharpen):
    for bits in ORDERS:
        original, _, _ = plan(bits, 1024, sharpen)
        # Target .010 weighted debit in a grid of 32 units, allowing up to .0126.
        delta = min(1024, max(128, 32*ceil(original*32/.010)))
        width = 2*M*delta+SLACK
        loss, fixed, scaled = plan(bits, delta, sharpen)
        proofs, answers = prices(width, bits)
        print("Greedy, TF, width, loss, floors, sieve days, proof pair, days/answer",
              sharpen, bits, width, *(round(x, 8) for x in
                                    (loss, fixed, scaled, sieve_days(bits), *proofs, *answers)))


if __name__ == "__main__":
    poisson()
    miniature()
    compare(False)
    compare(True)
    loss, fixed, scaled = plan(39, 288, True, show=True)
    print("Chosen TF39 loss, floors", loss, fixed, scaled)
    assert min(fixed, scaled) > .50
    assert min(prices(2*M*288+SLACK, 39)[1]) > 8.55
