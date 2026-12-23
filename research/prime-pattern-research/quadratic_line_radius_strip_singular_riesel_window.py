"""Dyadic E^7 blocks, a centered Riesel certificate and a prime-weighted sieve."""

from collections import Counter
from fractions import Fraction as F
from math import isqrt

from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_riesel import half_ladder, mark, ring_trace, trace_ladder
from quadratic_line_radius_strip_ternary_line import SQUARE, log_interval, median, pairs, trial
from structure import primes_through


T = 332_192_806
A = 110_730_937
LOWER = T+1
UPPER = T+3
LEVEL = 27_682_500
Y = 1 << 19
EPS = F(1, 1 << 120)
LOG2_LO, LOG2_HI = log_interval(3)


def down(value, digits=12):
    return int(value*10**digits)/10**digits


def sieve_bounds():
    low54, high54 = log_interval(9)
    assert LOWER*LOG2_LO > 99_999_999*(3*LOG2_HI+high54)
    assert UPPER*LOG2_HI < 100_000_000*(3*LOG2_LO+low54)
    assert UPPER <= 3*A-2
    assert (UPPER+1)//2+30+2*LEVEL+120 < T-32-A
    assert A+2+2*LEVEL < LOWER
    assert UPPER*LOG2_HI < 2**28
    assert (UPPER+1)//2+120+60+30 < T-32-A
    # Weighted log of short products through n is at most w(1 + log n).
    loss = 32*(1+32*LOG2_HI)
    old = F(UPPER, LEVEL-10240)*F(1024, 1023)
    new = UPPER/(LEVEL-loss)
    assert new < F("12.0005") and old < F("12.017")
    print("log loss cap, pair multiplier fixed / averaged",
          float(loss), float(old), float(new))
    return old, new


def block_probability(w, rows, factor):
    n = 1 << w
    low = 3/(UPPER*LOG2_HI)
    high = 3/(LOWER*LOG2_LO)
    mean = n*(low-EPS)
    second = n*(n-1)*(high*3/(UPPER*LOG2_LO)*factor+EPS)
    optimal = 1+int(second/mean)
    bound = (2*optimal*mean-second)/(optimal*(optimal+1))
    # Small square cofactors are prime up to Y². Above that use all integers.
    tail = F(4, 19*Y)+F(1, Y**2-1)
    false = 3*tail/((LOWER-120)*LOG2_LO)+F(1, 2**60)+2*EPS
    debit = rows*n*false
    net = 1-(1-bound)**rows-debit
    print("w, draws, moment integer, hit, debit, net",
          w, rows, optimal, down(bound), float(debit), down(net))
    return net


def costs():
    prefix = UPPER-A-1
    tail = A-2
    squares = 2*prefix+tail
    assert squares == 553_654_677
    linear = 8*prefix+3*tail
    # All model years here are 365 days.
    for price in (F(0), F(1, 1000)):
        both = 2*SQUARE*squares+price*linear
        free = (365-75-1)*86400-both
        print("separate linear cost, proof days, seconds/block at 8 and 9",
              float(price), float(both/86400), free//8, free//9)
    for w, rows in ((26, 9), (31, 8), (32, 8)):
        n = 1 << w
        visits = rows*(F("2.08")*n+43388)
        assert visits < 72_000*10**6
        print("width, total random bytes rounded per block, clears upper, 1ms days",
              w, rows*((T-w-A+7)//8), int(visits)+1, rows*n/86_400_000)
    # Population survivor odds with the same wheel, endpoint slack and proof.
    delta = 1/(2*(19*LOG2_LO)**2)
    lo = F("1.781")*19*(1-delta)/UPPER*(1-2*EPS)
    hi = F("1.782")*19*(1+delta)/LOWER*(1+2*EPS)
    tries = median(hi), median(lo)
    years = [((count+1)*SQUARE*squares+75*86400+F(count, 1000))/(365*86400)
             for count in tries]
    print("independent screened tests, fused years", tries, [float(y) for y in years])


def multiplicities():
    checks = 0
    for size in range(2, 129):
        for modulus in range(1, 129):
            q, r = divmod(size, modulus)
            count = r*(q+1)*q+(modulus-r)*q*(q-1)
            assert count == 2*sum(size-d for d in range(modulus, size, modulus))
            assert count*modulus <= size*(size-1)
            checks += 1
    print("pair inequalities", checks)


def gap(a, multiplier, centered=True):
    D = 1 << a
    t = multiplier % D
    if centered and t >= D//2:
        t -= D
    c = (multiplier-t)//D
    test = t*t+4*c
    return c == 0 or isqrt(test)**2 != test


def proofs():
    stats = Counter()
    for a in range(4, 8):
        D = 1 << a
        for k in range(1, D**2//4+1):
            n = D*k-1
            if n % 3 != 1:
                continue
            first = half_ladder(a, k, n)
            second = trace_ladder(a, k, n)
            assert 2*first % n == second == ring_trace(n)
            prime = trial(n)
            assert (not first and gap(a, k)) == prime
            stats["tested"] += 1
            stats["prime"] += prime
            stats["prime c=0"] += prime and k < D//2
            stats["trace-only errors"] += not first and not prime
    for a in range(4, 13):
        D = 1 << a
        for u in (1, 2, 3, D//8):
            for v in (1, 2, 3, D//8):
                n = (D*u-1)*(D*v+1)
                if n >= D**3//4:
                    continue
                k = (n+1)//D
                assert not gap(a, k)
                stats["planted"] += 1
                stats["uncentered errors"] += gap(a, k, False)
    print("centered criterion", dict(stats))


def triangular_root(residue, modulus):
    # Signed j gives T_(2j) = j(2j+1), including the negative branch.
    root = 0
    precision = 1
    while precision < modulus:
        precision = min(modulus, max(2, precision**2))
        error = root*(2*root+1)-residue
        root = (root-error*pow(4*root+1, -1, precision)) % precision
    return root


def root_block(residue, modulus, size):
    end = residue+(2*size-1)*modulus
    bits = 0
    bound = isqrt(end//4)
    for i in range(-bound, bound+1):
        pent = 2*i*(3*i-1)
        if pent > end:
            continue
        v = (isqrt(8*(end-pent)+1)-1)//2
        lo = -((v+1)//2)
        j = lo+(triangular_root((residue-pent) % modulus, modulus)-lo) % modulus
        while j <= v//2:
            h, rem = divmod(pent+j*(2*j+1)-residue, modulus)
            assert rem == 0 and 0 <= h < 2*size
            if h >= size:
                bits ^= 1 << (h-size)
            j += modulus
    return bits


def blocks(heights):
    stats = Counter()
    for a in heights:
        D = 1 << a
        start = D*(2*pow(D, -1, 3) % 3)-1
        euler = euler_product(1 << (3*a-7), (1, 2, 4))
        for w in (1, 2, 3):
            k = 3*a-5-w
            if k < a:
                continue
            size = 1 << w
            Q = 1 << (k-3)
            for u in range(1 << (k-a)):
                low = start+3*D*u
                residue = (low-7)//24
                assert low % 24 == 7 and 0 <= residue < Q
                labels = [low+3*(size+i)*(1 << k) for i in range(size)]
                flags = [int(euler >> ((n-7)//24)) & 1 for n in labels]
                assert flags == [mark(n) for n in labels] == [pairs(n) % 2 for n in labels]
                packed = sum(bit << i for i, bit in enumerate(flags))
                assert packed == root_block(residue, Q, size)
                sieve = packed
                for p in primes_through(13):
                    if p <= 3:
                        continue
                    root = -labels[0]*pow(3 << k, -1, p) % p
                    for i in range(root, size, p):
                        sieve &= ~(1 << i)
                stats["blocks"] += 1
                stats["labels"] += size
                stats["marks"] += sum(flags)
                for i, n in enumerate(labels):
                    t = (n+1)//D
                    prime = trial(n)
                    assert (not half_ladder(a, t, n) and gap(a, t)) == prime
                    assert (not trace_ladder(a, t, n) and gap(a, t)) == prime
                    assert not prime or sieve & (1 << i)
                    stats["primes"] += prime
                    stats["screened extras"] += (sieve >> i) & 1 and not prime
                    # All descending triangular addresses at this endpoint.
                    mask = sum(1 << (i-j*(j+1)//2) for j in range(size)
                               if j*(j+1)//2 <= i)
                    center = n+(3 << (k-3))
                    direct = sum(mark(center-(3 << (k-3))*(2*j+1)**2)
                                 for j in range(size) if j*(j+1)//2 <= i)
                    assert (packed & mask).bit_count() % 2 == direct % 2
                    stats["quadratic masks"] += 1
    print("heights", heights, dict(stats))


if __name__ == "__main__":
    original, refined = sieve_bounds()
    for factor in (original, refined):
        for w, rows in ((25, 9), (26, 8), (26, 9), (30, 8), (31, 8), (32, 7), (32, 8)):
            passes = block_probability(w, rows, factor) > F(1, 2)
            assert passes == ((w == 26 and rows == 9) or (w == 32 and rows == 8)
                              or (factor == refined and w == 31))
    costs()
    multiplicities()
    proofs()
    blocks((4, 5, 6))
    blocks((7,))
