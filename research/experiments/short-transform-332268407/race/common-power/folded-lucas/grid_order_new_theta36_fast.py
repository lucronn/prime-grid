"""Hecke perturbations and a rank obstruction for a batch of raw eta parities."""
from fractions import Fraction
from math import isqrt, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_affine_depth import FACTORS, MAX_SMALL_CONDUCTOR, N, TWO, W
from grid_affine_parity import K_BITS, WIDTH
from grid_affine_rank import CUT
from grid_parallel_sqjointcmread import euler
from grid_strip_holdout import small_primes


def parity(limit):
    length = limit//24+1
    one = euler(1, length, 2)
    powers = euler(4, length, 2).mul_low(euler(8, length, 2), length)
    odd = one.mul_low(powers, length)
    full = euler(1, 4*length, 4)
    twice = full.mul_low(full, 4*length)
    fourth = twice.mul_low(twice, 4*length)
    out = np.zeros(limit+1, dtype=bool)
    for h in range(length):
        if 24*h+13 <= limit:
            assert int(fourth[4*h+2]) == 2*int(odd[h])
            out[24*h+13] = bool(int(odd[h]))
    return out


def equations():
    limit = 1 << 20
    first = 24*1500+13
    width, threshold = 64, 127
    marks = parity(limit)
    roots = np.arange(1, isqrt(limit)+1, 2)
    squares = np.zeros(limit+1, dtype=bool)
    squares[roots[roots % 3 != 0]**2] = True
    primes = [p for p in small_primes(threshold) if p > 3]
    labels = [first+24*i for i in range(width) if all((first+24*i) % p for p in primes)]
    assert labels and 25*labels[-1] <= limit
    adjusted = marks.copy()
    for n in labels:
        adjusted[n::n] ^= squares[1:limit//n+1]
    assert np.flatnonzero(marks[:25*first] ^ adjusted[:25*first]).tolist() == labels
    assert all(marks[25*n] != adjusted[25*n] for n in labels)
    checked = 0
    for p in primes:
        size = limit//p
        for source in (marks, adjusted):
            action = source[p::p].copy()
            action[p-1::p] ^= source[1:size//p+1]
            assert np.array_equal(action, squares[1:size+1] & (p % 24 == 13))
            checked += size
    print("Euler coefficients, independent toggles, Hecke comparisons",
          len(marks[13::24]), len(labels), checked)


def constants():
    # Count tags and upper-bound the extra coverage of larger Hecke primes.
    untouched = WIDTH-sum((WIDTH+p-1)//p for p in small_primes(4096) if p > 19)
    assert untouched == 4_927_574
    block = 1 << 20
    trial = list(small_primes(isqrt(1 << 27)))
    population = [0]*4
    coverage = total = 0
    for start in range(1 << 22, 1 << 27, block):
        flags = np.ones(block, dtype=bool)
        for p in trial:
            flags[-start % p::p] = False
        if start < WIDTH:
            primes = start+np.flatnonzero(flags)
            total += len(primes)
            coverage += int(((WIDTH-1)//primes).sum())
        if start >= 1 << 23:
            flags[(13-start) % 24::24] = False
            population[start.bit_length()-24] += int(flags.sum())
    assert (total, coverage) == (3_661_862, 9_665_171)
    print("Additional prime indices, extra coverage, minimum probes",
          total, coverage, 14_451_479-coverage)
    assert population == [449_449,862_627,1_657_478,3_189_980]
    t = 4_119_000
    sizes = population[:3]+[t-sum(population[:3])]
    assert 0 < sizes[-1] <= population[-1]
    tag_bits = sum((24+i)*count for i,count in enumerate(sizes))
    reciprocal = sum(Fraction(count, 1 << (23+i)) for i,count in enumerate(sizes))
    assert reciprocal < Fraction(172,1000)
    assert arb("0.172").exp()-1+TWO**-100 < arb("0.19")
    small_bits = prod(p for p in small_primes(4096) if p > 19).bit_length()
    margin = CUT-60-small_bits-tag_bits-t
    surplus = K_BITS-CUT-tag_bits-30
    assert (small_bits, tag_bits, margin, surplus) == (5788, 106_481_921, 15_181, 4_140_019)
    theta_error = arb("0.05")/(29*TWO.log())**2
    all_r = (TWO**30*(1-theta_error)-TWO**29*(1+theta_error))/(30*TWO.log())
    forbidden = 2*TWO**29/(8*(TWO**29/24).log())
    assert all_r-forbidden > N//29+2
    assert 4*W <= MAX_SMALL_CONDUCTOR and 4*W*2**30 < 2**56
    density = arb(W)/prod(p-1 for p in FACTORS)/(N*TWO.log())
    assert 1/(density*TWO**29) < arb("0.08")
    assert TWO**-margin < density/TWO**40
    assert density/18 > TWO**-30 and density/96 > TWO**-32
    print("Tag counts, bit bound, lift margin, row margin", sizes, tag_bits, margin, surplus)
    print("Log2 rank strictly above, all and masked", t-30, t-32)


def norm_bit(n):
    """Count x²+3y²=n with x positive odd and y positive even."""
    assert n % 24 == 13 and n < 1 << 50
    y = np.arange(2, isqrt(n//3)+1, 2, dtype=np.int64)
    rem = n-3*y*y
    root = np.sqrt(rem).astype(np.int64)
    return int(np.count_nonzero(root*root == rem)) % 2


def minor():
    low = 1 << 19
    stride = low//2
    tags = (5,7,11)
    modulus = 17**2*prod(tags)
    increments = (44_506,15_895,50_575)
    columns = (172370,105611,77000,232771,111680,156186,350105,283346)
    rows = (66884,83901,97739,68941,69859,86876,94169,111186)
    for p,d in zip(tags,increments,strict=True):
        assert d % (modulus//p) == 0 and d % p
    for v,c in enumerate(columns):
        assert c % modulus == (61105+sum(d for j,d in enumerate(increments)
                                        if v >> j & 1)) % modulus
    assert {(c+stride)//low for c in columns} == {0,1}
    masks = []
    for u,h in enumerate(rows):
        before = after = 0
        for v,c in enumerate(columns):
            first = 13+24*(low*h+c)
            last = first+4*24*stride
            assert last % 17 == 0 and last % 17**2
            different = [p for j,p in enumerate(tags) if (u^v) >> j & 1]
            if u == v:
                assert fmpz(first).is_prime()
            else:
                assert all(first % p == 0 for p in different)
                assert any(first % (p*p) for p in different)
            bits = [norm_bit(first+24*stride*i) for i in range(5)]
            assert bits[0] == (u == v) and not bits[-1]
            before |= (sum(bits[:-1]) % 2) << v
            after |= (sum(bits[1:]) % 2) << v
        assert before ^ after == 1 << u
        masks.append((before,after))
    print("Row masks before and after one stride", masks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    start = process_time()
    equations()
    constants()
    minor()
    print("CPU seconds", process_time()-start)
