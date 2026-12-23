"""Deterministic ceilings for double strikes on the quartic multiplier list."""

from itertools import combinations
from math import isqrt
from time import process_time

import numpy as np
from flint import arb, ctx

from grid_heritage_supply import H, LIMIT, S, SURVIVORS
from grid_strip_holdout import small_primes

WIDTH = (LIMIT+1)//3
STOP = 64*LIMIT
SCALE = 1 << 120
PI = arb.pi


def prime_bins():
    """Sieve 8j+1. Round reciprocals upward within each block of 8192 slots."""
    odd = [(p, (p*p-1)//8) for p in small_primes(isqrt(STOP)) if p != 2]
    step = 1 << 22
    width = 1 << 13
    for low_bit in range(26, 33):
        count = first = second = 0
        for start in range(1 << (low_bit-3), 1 << (low_bit-2), step):
            flags = np.ones(step, dtype=bool)
            for p, square in odd:
                if square >= start+step:
                    break
                offset = square-start
                flags[offset if offset >= 0 else offset % p::p] = False
            for index, size in enumerate(flags.reshape(-1, width).sum(axis=1)):
                q = 8*(start+width*index)+1
                mass = int(size)*SCALE
                count += int(size)
                first += -(-mass // (q*(q-1)))
                second += -(-mass // (q*(q-1)**2))
        yield low_bit, count, arb(first)/SCALE, arb(second)/SCALE


def spectrum():
    """The Fourier l1 norm of the allowed signed classes modulo 17."""
    a = (pow(2, S+H, 17) - pow(2, H, 17)) % 17
    forbidden = [v for v in range(17) if pow(a*v, 4, 17) == 16]
    assert forbidden == [3, 5, 12, 14]
    return (13 + sum(abs(sum((2*PI()*j*v/17).cos() for v in forbidden))
                     for j in range(1, 17)))/17


def kernel(m, n):
    """Sine-window interpolation of the centered Dirichlet kernel of order m."""
    d = m//2
    assert m == 2*d+1 and n > d
    size = n+d
    angle = PI()/(n+1)
    coeff = [((n-j)*(j*angle).cos() + ((j+1)*angle).sin()/angle.sin())/(n+1)
             for j in range(1, d+1)]
    assert all(c > 0 for c in coeff)
    return sum(abs(1 + 2*sum((2*PI()*j*l/size).cos()/c
                             for j, c in enumerate(coeff, 1)))
               for l in range(size))/size


def short_bound(low, first, second, m, n, norm):
    qmax = 1 << (low+1)
    b = 17*((WIDTH+17*(m-1)-1)//(17*(m-1)))
    assert (m-1)*b >= WIDTH and n*b < qmax//2
    main = 4*SURVIVORS*first*(m*b)*13/17
    disk = 1-PI()**2*((n*b)**2 + WIDTH**2)/(32*qmax**2)
    assert disk > 0
    error = (8*SURVIVORS*second).sqrt()*2*qmax/(PI().sqrt()*disk)
    return main, error*norm*kernel(m, n)


def weight(x):
    return (arb(x).log()/256).exp()-1


def tail():
    """Gaussian lattice area and BMOR theta errors for primes 1 mod 8."""
    start = STOP
    total = weighted = arb(0)
    while start < LIMIT**2:
        end = min(101*start//100, LIMIT**2)
        x, y = arb(start), arb(end)
        qcount = ((y-x)/4 + (x/x.log() + y/y.log())/840)/x.log()
        pairs = (13*LIMIT/(51*x.sqrt()) + 13*arb(2).sqrt())**2
        allowance = qcount*4*pairs/(x-1)
        total += allowance
        weighted += allowance*weight(y)
        start = end
    return total, weighted


def small_check():
    """Compare the signed count with enumeration of every nonzero coefficient."""
    size = 128
    selected = [v for v in range(1, size) if v % 6 in (1, 5) and v % 17 not in (3, 5, 12, 14)]
    signed = [v if v % 6 == 1 else -v for v in selected]
    count = 0
    for q in small_primes(2*size):
        if q <= size or q % 8 != 1:
            continue
        pairs = sum((v*v+w*w) % q == 0 for v, w in combinations(selected, 2))
        roots = [r for r in range(q) if r*r % q == q-1]
        oriented = sum((y-r*x) % q == 0 for r in roots for x in signed for y in signed)
        hits = [sum(pow(a*v, 4, q) == q-1 for v in selected) for a in range(1, q)]
        assert max(hits) <= 2 and 2*pairs == oriented and hits.count(2) == 4*pairs
        count += pairs
    assert count > 0
    print("Small pairs", count)


def replay():
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    small_check()
    norm = spectrum()
    print("Fourier mass", norm)
    total = weighted = arb(0)
    choices = [(71, 104), (41, 103), (23, 81), (13, 59), (7, 39), (5, 28), (3, 17)]
    for (low, count, first, second), (m, n) in zip(prime_bins(), choices, strict=True):
        if low == 27:
            assert count == 1_756_523
        main, error = short_bound(low, first, second, m, n, norm)
        cost = (main+error)*weight(1 << (low+1))
        print(low, count, first.str(14), second.str(14), main.str(10), error.str(10), cost.str(10))
        if low == 26:
            assert count == 911_650
            assert main+error < arb("113090.017") and cost < arb("8577.187")
            print("Lower interval, square-root pairs only", main+error, cost)
        else:
            total += main + error
            weighted += cost
    rest, weighted_rest = tail()
    total += rest
    weighted += weighted_rest
    print("Tail", rest.str(12), weighted_rest.str(12))
    print("Double strikes, weighted", total, weighted)
    assert total < 134_921 and weighted < 11_221
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    replay()
