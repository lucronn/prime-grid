"""Move whole screened strips while retaining the sphere Lucas proof."""
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_sphere_lucas import candidate, certify
from grid_sphere_orbitsigns import remaining_labels
from grid_sphere_scalefold import unit
from grid_strip_holdout import small_primes
from grid_translate_family import B, E, J, R


DEPTH = 4*J
MIN_R = (2*(R+B)+4)//3
TOP = 1 << 30
CUTOFF = TOP//22


def split_counts(n):
    """Sieve primes of both quadratic signs at the distinct values of floor(n/i)."""
    root = isqrt(n)
    quotients = [n//i for i in range(1, root+1)]
    quotients.extend(range(quotients[-1]-1, 0, -1))

    def initial(x):
        blocks, r = divmod(x, 8)
        # Count odd integers greater than one by their character at two.
        return [2*blocks+(r >= 1)+(r >= 7)-1, 2*blocks+(r >= 3)+(r >= 5)]

    table = {x: initial(x) for x in quotients}
    for p in range(3, root+1, 2):
        earlier = table[p-1]
        if table[p] == earlier:
            continue
        flip = int(p % 8 in (3, 5))
        for x in quotients:
            if x < p*p:
                break
            split, inert = table[x//p]
            table[x][flip] -= split-earlier[0]
            table[x][1-flip] -= inert-earlier[1]
    return table


def probability_bound():
    """Check the exact constants for the simultaneous deep-screen estimate."""
    control = split_counts(100_000)
    primes = list(small_primes(100_000))[1:]
    for x, pair in control.items():
        counts = Counter(int(p % 8 in (3, 5)) for p in primes if p <= x)
        assert [counts[0], counts[1]] == pair
    table = split_counts(TOP)
    end = split_counts(DEPTH)[DEPTH]
    assert sum(end)+1 == 39_155_483
    assert table[TOP//2][0] == 14_095_780 and table[CUTOFF][0] == 1_466_609
    assert CUTOFF > 2*J//8 and TOP//2 < DEPTH < TOP
    mass = Fraction(end[0]-table[TOP//2][0], TOP//2+1)
    for i in range(2, 22):
        x, y = TOP//i, TOP//(i+1)
        mass += Fraction(table[x][0]-table[y][0], y+1)
    assert mass < Fraction(81, 1000)
    max_bits = 2+26*table[CUTOFF][0]
    assert max_bits == 38_131_836 and CUTOFF < (1 << 26)
    print("Cutoff, split counts at cutoff and depth, reciprocal upper bound",
          CUTOFF, table[CUTOFF][0], end[0], float(mass))

    dimension, random_bits, degree = 1_000_000, 16_000_000, 530_000
    assert MIN_R == 110_730_948 and MIN_R >= 2*(R+B-MIN_R)+2
    # Sum the increasing binary weights by a geometric series.
    assert MIN_R+dimension+max_bits+random_bits+1 <= R-4
    assert degree*30 < random_bits
    assert dimension < 2**20 and MIN_R > (R+3)//2+3+20
    m, keep = 3_000_000, 200_000
    limit = (m-keep)//2
    mean = m*81//1000
    assert 16*mean**2 < (limit-degree//2)*(limit-degree)
    assert 4*(degree//2)-1-dimension == 59_999
    print("Simultaneous union failure upper bound 2^-59999")


def full_band():
    """Use the saved actual mask and construct the odd primorial displacement."""
    groups = Counter()
    sample = {}
    for residue, labels in remaining_labels():
        assert np.all(labels % 12 == residue)
        assert np.all(labels[1:] > labels[:-1]) and np.max(np.abs(labels)) <= J
        if residue == 3:
            assert labels[0] == -189_812_517
        groups.update({i: int(np.count_nonzero(labels % 8 == i)) for i in (1, 3, 5, 7)})
        sample[residue] = int(labels[len(labels)//2])
    assert sum(groups.values()) == 12_266_645 and min(groups.values()) >= 3_000_000
    print("Labels by j modulo 8", dict(groups))
    assert (2 << (2*B))-J*J == 94_338_007
    # |z'|/2^R < J+1/16 for 1 <= displacement < 2^(R-4).
    assert 256*((2 << (2*B))-(1 << 26)) > (16*J+1)**2
    start = process_time()
    odd = fmpz.primorial_ui(1 << 25)//2
    free = R-4-MIN_R-odd.bit_length()
    assert odd.bit_length() == 48_402_919 and free == 6_962_522
    assert 6*R-4*(MIN_R+free-1)+49 == 525_804_531
    assert 2*MIN_R-1+6*(R+B-MIN_R) == 553_654_727
    print("Odd primorial bits, free bits, construction CPU seconds",
          odd.bit_length(), free, process_time()-start)
    tests = (3, 7, 17, 41, 257, 65537, 1048573, 33554393, 33554467, 878814913)
    residues = {p: int(odd % p) for p in tests}
    for p, value in residues.items():
        assert fmpz(p).is_prime()
        assert (value == 0) == (p < (1 << 25))
    for j in sample.values():
        moved = (fmpz(j) << (R-MIN_R))-odd
        assert moved % 2 and abs(moved).bit_length() <= R+B-MIN_R+1
        for p, value in residues.items():
            orig = (1+pow(2, R, p)*j) % p
            z = (1+pow(2, MIN_R, p)*int(moved % p)) % p
            assert z == (orig-pow(2, MIN_R, p)*value) % p
            if p < (1 << 25):
                assert z == orig and (pow(2, E, p)-z*z) % p
    print("Full-size modular checks", len(tests)*len(sample))

    # The first split prime above the transfer cutoff can reject a translation.
    p = next(v for v in range((1 << 25)+1, (1 << 25)+200, 2)
             if v % 8 in (1, 7) and fmpz(v).is_prime())
    original = 1-pow(2, R, p)*189_812_517
    shift = pow(2, MIN_R, p)*int(odd % p)
    assert (pow(2, E, p)-original**2) % p == 17_840_556
    assert (pow(2, E, p)-(original-35_526_165*shift)**2) % p == 0
    print("Divisor above the cutoff", p)


def reduced():
    """Compare transferred sieves, full labels and arbitrary-shift histograms."""
    r, b, e = 70, 5, 51
    bound = isqrt(2 << (2*b))
    height = 1 << (r+b)
    primes = list(small_primes(4*bound))
    product = 3*prod(p for p in primes if p <= 17 and p % 8 in (1, 7))
    shifts = (0, 1, 3, 7)
    modulus = 8 << r
    q = 1 << ((r+2)//2)
    deltas = [product << (e+i) for i in range(len(shifts))]
    assert sum(deltas) < (1 << (r-4))
    phases = []
    for index, shift in enumerate(shifts):
        a, b0 = unit(2+shift, modulus)
        slope = 2*unit(q, modulus)[1]*b0*pow(a, -1, modulus) % modulus
        divisor = gcd(slope, modulus)
        assert deltas[index] % divisor == 0
        phases.append(deltas[index]//divisor*pow(slope//divisor, -1, modulus//divisor)
                      % (modulus//divisor))

    counts = Counter()
    seen = set()
    for j in range(-bound, bound+1):
        if not j % 2 or not (1+(j << r)) % 3:
            continue
        original = candidate(r, b, j)
        source = {p for p in primes if p <= 17 and original % p == 0}
        hist = [Counter(), Counter()]
        for mask in range(1 << len(shifts)):
            subset = [i for i in range(len(shifts)) if (mask >> i) & 1]
            delta = sum(deltas[i] for i in subset)
            z = 1+(j << r)-delta
            moved_r = (delta & -delta).bit_length()-1 if delta else r
            moved_j = (z-1) >> moved_r
            moved_b = r+b-moved_r
            n = candidate(moved_r, moved_b, moved_j)
            assert n == 2*height*height-z*z and n not in seen
            seen.add(n)
            assert {p for p in primes if p <= 17 and n % p == 0} == source
            counts["labels"] += 1
            counts["low survivors"] += int(not source)
            counts["deep survivors"] += int(all(n % p for p in primes))
            prime = bool(fmpz(n).is_prime())
            assert certify(moved_r, moved_b, moved_j) == prime
            counts["primes"] += int(prime)
            phase = 2+q*sum(phases[i] for i in subset)
            for shift in shifts:
                x, y = unit(phase+shift, modulus)
                raw = x*z+2*y*height
                signed = raw if raw % 4 == 1 else -raw
                hist[len(subset) % 2][shift, signed % modulus] += 1
        assert hist[0] == hist[1]
        counts["histograms"] += len(shifts)
    print("Reduced", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    reduced()
    probability_bound()
    full_band()
    print("CPU seconds", process_time()-started)
