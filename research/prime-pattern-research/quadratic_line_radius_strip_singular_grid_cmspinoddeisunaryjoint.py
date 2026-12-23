"""Adaptive wheel signs, weighted support intersections and rigorous mean intervals."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear import grids
from quadratic_line_radius_strip_singular_grid_cmspintail import factors
from structure import primes_through

EXTRA = (5, 7, 11, 13)
SMALL = prod(EXTRA)
PERIOD = 24*SMALL
SCALE = 1 << 80
K = 166_490_646
SIGNS = [[int(pow(a, (p-1)//2, p) == p-1) << j for a in range(p)]
         for j, p in enumerate(EXTRA)]


def up(a, b):
    return (a+b-1)//b


def product_bound(values, high):
    result = SCALE
    for v in values:
        result = (result*v + (SCALE-1 if high else 0))//SCALE
    return result


def root(value, t, high):
    for _ in range(t):
        value = isqrt(value*SCALE)+int(high)
    return value


def extra_bits(a):
    return sum(row[a % p] for row, p in zip(SIGNS, EXTRA))


def character_sums():
    """Units in one period grouped by seven character signs."""
    sums = [0]*128
    counts = [0]*128
    for a in range(1, PERIOD, 2):
        if gcd(a, PERIOD) != 1:
            continue
        key = (a % 8 not in (1, 7)) + 2*(a % 3 != 1) + 4*(a % 4 == 3) + 8*extra_bits(a)
        counts[key] += 1
        head = sum(SCALE//(a+PERIOD*i) for i in range(8))
        x = a+8*PERIOD
        term = SCALE
        tail = SCALE*PERIOD//(2*x) + SCALE*PERIOD**2//(12*x*x)
        for j in range(1, 7):
            term = term*a//(8*PERIOD)
            tail += (-1 if j % 2 else 1)*(term//j)
        sums[key] += head + tail//PERIOD
    assert min(counts) == max(counts) and sum(counts) == 8*prod(p-1 for p in EXTRA)
    for j in range(7):
        bit = 1 << j
        for i in range(128):
            if not i & bit:
                sums[i], sums[i+bit] = sums[i]+sums[i+bit], sums[i]-sums[i+bit]
    error = up(3*SCALE, 10**6)
    assert min(sums[1:])-error > SCALE//20
    residue = SCALE*sum(counts)//PERIOD
    print("Conductor, units, minimum nonprincipal", PERIOD, sum(counts), (min(sums[1:])-error)/SCALE)
    return ([residue]+[v-error for v in sums[1:]], [residue+1]+[v+error for v in sums[1:]])


def branch_group(t, branch):
    masks = [0, 1, 2, 3]
    for j in range(t-1):
        generator = (8 << j) + 4*((branch >> j) & 1)
        masks += [mask ^ generator for mask in masks]
    assert len(set(masks)) == 2 << t
    return masks


def wheel_products(extended):
    """Group the split wheel primes by their actual local signature."""
    lower, upper = {}, {}
    counts = Counter()
    for residue in (1, 7, 17, 23):
        limit = 1 << (23 if extended and residue in (1, 7) else 16)
        flags = bytearray([1])*(1+(limit-residue)//24)
        if residue == 1:
            flags[0] = 0
        for p in primes_through(isqrt(limit))[2:]:
            first = -residue*pow(24, -1, p) % p
            if residue+24*first == p:
                first += p
            if first < len(flags):
                flags[first::p] = bytes(1+(len(flags)-1-first)//p)
        for i, present in enumerate(flags):
            if not present:
                continue
            p = residue+24*i
            if p in EXTRA:
                continue
            key = (residue, extra_bits(p))
            counts[key] += 1
            lower[key] = lower.get(key, SCALE)*(p+1)//(p-1)
            upper[key] = up(upper.get(key, SCALE)*(p+1), p-1)
    assert sum(counts.values()) == (142543 if extended else 3352)-89-1
    return lower, upper


def ratio_at_one(t, branch, ls, wheel, high):
    l_product = product_bound((ls[mask] for mask in branch_group(t, branch)), high)
    amplitude = root(l_product, t, high)
    ratios = [amplitude]
    for p in EXTRA:
        den = (p-1)**2 if p == 7 else p*p-1
        ratios.append(SCALE*p*p//den + int(high))
    for (residue, bits), value in wheel.items():
        good = residue in (1, 7) and bits % (1 << (t-1)) == (0 if residue == 1 else branch)
        if not good:
            ratios.append(value)
    if high:
        ratios.append(up(65536*SCALE, 65536-3))
    return product_bound(ratios, high)


def gamma_reciprocal(t, high):
    count = 16384
    d = 1 << t
    running = SCALE
    for j in range(1, count+1):
        num = running*(d*j+1)
        running = up(num, d*j) if high else num//(d*j)
    den = d*root((count+int(not high))*SCALE, t, not high)
    return up(running*SCALE, den) if high else running*SCALE//den


def batch_mean(t, q, n, amplitude, gamma, high):
    log_lo = (2*K-2)*693147180//10**9-16384
    log_hi = up(2*K*693147181, 10**9)+16384
    log_x = log_lo if high else log_hi
    power = root(log_x*SCALE, t, high)
    term = product_bound((amplitude, gamma, power), high)
    numerator = 7*q*n*term
    return up(numerator, log_x)+1 if high else numerator//log_x-1


def means():
    ls = character_sums()
    gamma = {t: [gamma_reciprocal(t, high) for high in (False, True)] for t in range(1, 6)}
    for extended in (False, True):
        wheel = wheel_products(extended)
        plans = [(1024, 7997), (16384, 603)] if extended else [(16384, 681)]
        for t in range(1, 6):
            ratios = [sum(ratio_at_one(t, branch, ls[h], wheel[h], h)
                          for branch in range(1 << (t-1))) for h in (False, True)]
            for q, n in plans:
                low, high = [batch_mean(t, q, n, ratios[h], gamma[t][h], h) for h in (False, True)]
                assert 0 < low < high
                if not extended and t == 1:
                    assert low < 3571204*SCALE//1000 < 3571230*SCALE//1000 < high
                if not extended and t == 2:
                    assert 47*SCALE < low < high < 81*SCALE
                print("t, q, n, grid and batch (outward 1e-9)", t, q, n,
                      low*10**9//(n*SCALE), up(high*10**9, n*SCALE),
                      low*10**9//SCALE, up(high*10**9, SCALE))


def multiply(a, b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(len(a))]


def local_checks():
    stats = Counter()
    for t in range(1, 6):
        for signs in product((1, -1), repeat=t+1):
            expected = [sum(signs[0]**j for j in range(i+1))
                        if i % 2 == 0 or min(signs[1:]) == 1 else 0 for i in range(9)]
            lhs = expected
            for _ in range(t):
                lhs = multiply(lhs, lhs)
            raw = [1]+[0]*8
            group = [1]
            for sign in signs:
                group += [v*sign for v in group]
            for v in group:
                raw = multiply(raw, [v**i for i in range(9)])
            correction = [1]+[2 if signs[0] == 1 and min(signs[1:]) < 0 and i % 2 == 0 else 0
                              for i in range(1, 9)]
            for _ in range(t):
                correction = multiply(correction, correction)
            assert lhs == multiply(raw, correction)
            stats["coefficients"] += len(lhs)
            stats["wrong"] += sum(a != b for a, b in zip(lhs, raw))
    assert stats["wrong"]
    print("Local checks", dict(stats))


def positive_counts(limit, c):
    result = bytearray(limit)
    for u in range(1, isqrt(limit-1)+1):
        for v in range(1, isqrt((limit-1-u*u)//c)+1):
            result[u*u+c*v*v] += 1
    return result


def miniature():
    stats = Counter()
    limit = (5 << 7)**2
    tables = [positive_counts(limit, 15), positive_counts(2*limit, 5)]
    primes = set(primes_through(limit))
    for k, d, s in ((6, 3, 2), (7, 4, 3)):
        size, q = 5 << k, 1 << s
        for x0, y0 in grids(size, q, d, 5):
            branch = extra_bits(2*y0*y0-x0*x0) & 1
            for y in (y0, y0+3*size//8):
                for j in range(-q, q):
                    x = x0+j*(size//q)
                    n = 2*y*y-x*x
                    if not (x % 3 and abs(x) < y and size*size//8 <= n < size*size):
                        continue
                    assert extra_bits(n) & 1 == branch
                    powers = factors(n)
                    def ideal_count(choice):
                        count = 1
                        for p, e in powers:
                            sign = (p % (4 if choice else 3) != 1) ^ (extra_bits(p) & 1)
                            count *= 1-e % 2 if sign else e+1
                        return count
                    pairs = tables[branch][n << branch]
                    assert ideal_count(branch) == 2*pairs
                    stats["positions"] += 1
                    stats["nonprimitive"] += gcd(x, y) > 1
                    beta = all(p % 3 == 1 or e % 2 == 0 for p, e in powers)
                    if beta and not pairs:
                        stats["thinned "+str(branch)] += 1
                    if n in primes:
                        assert pairs == 1 and ideal_count(1-branch) == 0
                        stats["wrong sign prime losses"] += 1
                    if gcd(n, SMALL) != 1:
                        continue
                    stats["all units"] += 1
                    signs = extra_bits(n)
                    old_mark = prod(e+1 for _, e in powers)//2 % 2
                    active = beta
                    for t in range(1, 6):
                        if t > 1:
                            bit = 1 << (t-2)
                            active = active and all(e % 2 == 0 or
                                not (extra_bits(p) ^ (signs if p % 4 == 3 else 0)) & bit
                                for p, e in powers)
                        if t == 2:
                            assert active == (beta and bool(pairs))
                        assert active or not (n in primes or old_mark)
                        stats["t"+str(t)] += active
                    stats["prime units"] += n in primes
                    stats["old marks"] += old_mark
    assert stats["thinned 0"] and stats["thinned 1"] and stats["nonprimitive"]
    print("Miniature", dict(stats))


if __name__ == "__main__":
    local_checks()
    miniature()
    means()
