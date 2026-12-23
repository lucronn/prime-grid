"""Exact truncated projection checks and mixed-phase controls."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, lcm, prod

import numpy as np
from flint import fmpz_poly

from prime_norm_window_heat import H
from prime_norm_window_twist import cyclotomic, dilation, powers, relative_density


def local(p, t, m):
    """Two nonzero values of the correction at level t."""
    alpha = F(p, p-1)
    order = 0
    while m % p == 0:
        m //= p
        order += 1
    high = t*(t-1+2*alpha)/((t+alpha)*(t-1+alpha))
    low = (alpha-1)*(t-1+2*alpha)/(t-1+alpha)
    return high/(1+order), -low/(1+order)


@lru_cache(None)
def norm_hist(period):
    indices = np.arange(period)
    squares = (indices*indices) % period
    return np.bincount(((squares[:, None]+squares) % period).ravel(), minlength=period).tolist()


def difference(p, t, m, k):
    if k % p**(t-1):
        return F(0)
    high, low = local(p, t, m)
    return low if k % p**t else high


def exact_local():
    stats = Counter()
    for p, top in ((5, 4), (13, 2), (17, 2), (29, 1)):
        for order in (0, 1, 3):
            m = p**order
            for t in range(1, top+1):
                q = p**t
                high, low = local(p, t, m)
                assert 0 < high <= 1 and -1 < low < 0
                for j in range(top+1):
                    b = p**j
                    period = max(q, b)
                    row = [F(0)]*b
                    for k, count in enumerate(norm_hist(period)):
                        row[k % b] += count*difference(p, t, m, k)
                    if j < t:
                        predicted = F(0)
                    elif j == t:
                        before = sum(local(p, h, m)[0] for h in range(1, t))
                        predicted = (dilation(m, b)-1-before)/b
                    else:
                        predicted = high/b
                    assert predicted >= 0
                    row[0] -= period**2*predicted
                    den = lcm(*(x.denominator for x in row))
                    polynomial = fmpz_poly([int(x*den) for x in row])
                    assert not polynomial % cyclotomic(b)
                    stats["character identities"] += 1
                    stats["primitive phases"] += b-b//p
                for k, count in enumerate(norm_hist(q)):
                    value = 1+sum(difference(p, h, m, k) for h in range(1, t+1))
                    baseline = F(count, q*q)
                    unit = F(relative_density(p, t, k), q)
                    predicted = baseline+(unit-baseline)/(1+order)
                    assert value*F(count, q*q) == predicted
                    stats["density identities"] += 1
    print("local", dict(stats))


def projection(bound, m, k):
    value = F(1)
    for d in range(5, bound+1, 4):
        factors = powers(d)
        if all(p % 4 == 1 for p, _ in factors):
            value += prod(difference(p, t, m, k) for p, t in factors)
    return value


def joint_test():
    stats = Counter()
    # At period 325 the test below includes the levels 5, 13, 25, 65 and 325.
    period = 325
    counts = norm_hist(period)
    k = np.arange(period)
    for m in (1, 5, 65, 125):
        value = np.ones(period)
        for d in (1, 5, 13, 25, 65, 325):
            if d > 1:
                value += np.array([float(prod(difference(p, t, m, r) for p, t in powers(d)))
                                   for r in range(period)])
            measured = np.fft.ifft(counts*value)/period
            for a, actual in enumerate(measured):
                b = period//gcd(period, a)
                full = float(dilation(m, b))
                assert abs(actual.imag) < 1e-11
                assert 1-1e-10 <= b*actual.real <= full+1e-10
                if b <= d:
                    assert abs(b*actual-full) < 1e-10
                else:
                    stats["incomplete"] += abs(b*actual-full) > 1e-7
                stats["phases"] += 1
        assert max(abs(value)) < period
    # The unrestricted cutoff at 13 includes only 1, 5 and 13.
    projected = [projection(13, 1, r) for r in range(65)]
    for i, term in enumerate(projected):
        assert term == 1+difference(5, 1, 1, i)+difference(13, 1, 1, i)
    assert stats["incomplete"]
    print("joint", dict(stats))


def incomplete_sums():
    stats = Counter()
    for b in (2, 3, 4, 8, 9, 13, 25, 36, 65, 125, 325):
        k = np.arange(b)
        for a in range(b):
            if gcd(a, b) > 1:
                continue
            complete = np.exp(2j*np.pi*((a*k*k) % b)/b).mean()
            for side in (9, 113, 1017):
                u = np.arange(33, 33+side)
                v = u+82
                first = np.exp(2j*np.pi*((a*u*u) % b)/b).mean()
                second = np.exp(2j*np.pi*((a*v*v) % b)/b).mean()
                error = abs(first*second-complete**2)
                logterm = 1+np.log(b)
                assert error <= 4*logterm/side+2*b*(logterm/side)**2
                stats["completions"] += 1
    # A denominator far above the squared side can mimic the constant.
    u = np.arange(12, 140)
    q = 10**12+1
    tiny = np.exp(2j*np.pi*u**2/q).mean()**2
    assert abs(tiny-1/q) > .99
    print("finite boxes", dict(stats))


def radial_packets():
    stats = Counter()
    for side in (24, 48, 96, 192):
        axis = np.arange(2*side, 3*side)
        k = axis[:, None]**2+axis**2
        radius = np.sqrt(k)
        weight = np.array([float(projection(13, 1, r)) for r in range(65)])[k % 65]
        target = .79*side
        other = 1.17*side
        unit = np.exp(2j*np.pi*(target*radius-.125))
        second = np.exp(2j*np.pi*(other*radius-.125))
        a = np.exp(2j*np.pi*(k % 5)/5)
        b = np.exp(4j*np.pi*(k % 13)/13)
        # Use genuinely complex profiles: the two traveling waves are independent.
        mixed = a*(unit+.25j/unit)+b*(.3*unit-.25/unit)
        mixed += (b-a)*(.45*second+.2j/second)
        paired = np.mean(weight*mixed/unit)
        prediction = 3/5+.3*3/13
        assert abs(paired-prediction) < 8/side
        assert abs(np.mean(weight*(a+.3*b))-prediction) < 4/side
        stats["lattice points"] += side**2
        stats["missing split correction"] += int(abs(np.mean(mixed/unit)-prediction) > .2)
        close = np.exp(2j*np.pi*radius/side**3)
        assert abs(np.mean(weight*a*close)-np.mean(weight*a)) < 36/side**2
        stats["close controls"] += 1
    print("radial", dict(stats))


def physical():
    h = H//2
    side = h-40_000
    assert 2048+1-8192*3//10 < -400
    assert 158_730_940-h-1 > -8_000_000
    assert 332_000_000+8192-2*side+60 < -104_000
    assert 110_000_000+h+1-2*(h-4096) < -56_000_000
    assert 2*side+109_000_000-8_000_000-2*(h+4096) > 1_000_000
    assert 3*8192+2048+10-104_000 < -70_000
    assert 2*8192+2048+60-40_000 < -21_000
    assert 2048+1100+67-h//2 < -83_000_000
    lower = 2*side-2106-2*8192-h-1053
    assert lower > 165_990_000
    print("absolute lower exponent", lower)


if __name__ == "__main__":
    exact_local()
    joint_test()
    incomplete_sums()
    radial_packets()
    physical()
