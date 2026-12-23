"""Test signed Lucas links and bound their explicit residue traffic on the grid."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_record_minus import trace
from grid_record_normpair import viewer_pairs
from grid_record_normscan import LAST, remaining_labels
from grid_sphere_lucas import candidate, powers, term
from grid_sphere_mirror import pair_gcd
from grid_translate_family import B, J, R

BITS = 2*R+26


def pixel_sign(r, b, j, pixel):
    """Jacobi symbol of the norm of an odd pixel plus sqrt(3), via reciprocity."""
    odd = (pixel*pixel-3)//2
    assert odd % 4 == 3
    t = pow(2, r, odd)
    reduced = (t*t*(2 << (2*b))-(1+j*t)**2) % odd
    return -int(fmpz(reduced).jacobi(odd))


def pixel_trace(r, b, j, n, pairs, offset):
    """Choose a pair or triple of prime pixels with a nonsquare norm."""
    for skip in range(len(pairs)):
        a, c = pairs[(offset+skip) % len(pairs)]
        sign = pixel_sign(r, b, j, a)*pixel_sign(r, b, j, c)
        if not sign:
            continue
        x, y = a*c+3, a+c
        assert fmpz(x*x-3*y*y).jacobi(n) == sign
        if sign == 1:
            x, y = 3*x+3*y, x+3*y
        norm = x*x-3*y*y
        assert fmpz(norm).jacobi(n) == -1
        return 2*(x*x+3*y*y)*pow(norm, -1, n) % n, sign
    raise AssertionError("All pair norms share divisors with the control")


def check_batches(pairs):
    labels = checked = shared = primes = 0
    selected = Counter()
    for b in range(1, 10):
        q = 2 << (2*b)
        radius = isqrt(q)
        screen = lcm(*range(1, 2*radius+1))
        for r in (2*b+2, 2*b+3, 2*b+7):
            numbers = {}
            for j in range(-radius, radius+1):
                if j % 2 and (1+(j << r)) % 3:
                    n = candidate(r, b, j)
                    if gcd(n, screen) == 1:
                        numbers[j] = n
            labels += len(numbers)
            loss = defaultdict(lambda: 1)
            for j, k in combinations(numbers, 2):
                gap, center = (k-j)//2, (k+j)//2
                common = gcd(numbers[j], numbers[k])
                assert common == pair_gcd(r, b, gap, center)
                loss[gap] *= common
                assert (q-gap*gap) % loss[gap] == 0
                checked += 1
                shared += common > 1
            modulus = lcm(*numbers.values())
            assert modulus*prod(loss.values()) == prod(numbers.values())
            x, y = powers(modulus, r)
            result = expected = 1
            for j, n in numbers.items():
                prime = bool(fmpz(n).is_prime())
                if prime:
                    primes += 1
                    expected *= n
                # The usual two traces and a signed three-index version.
                pair = term(x, y, modulus, b, j)
                first, second, third = q << (2*r-1), j*j << (2*r-1), j << r
                exponent = first-second-third
                assert exponent == (n+1)//2
                triple = trace(4, exponent, n)+2
                assert gcd(pair, n) == gcd(triple, n) == (n if prime else 1)
                seed, sign = pixel_trace(r, b, j, n, pairs, sum(selected.values()))
                selected[sign] += 1
                assert gcd(trace(seed, exponent, n)+2, n) == (n if prime else 1)
                result = result*pair % modulus
            assert gcd(result, modulus) == expected
    print("screened small labels, primes, pairs, nontrivial overlaps", labels, primes, checked, shared)
    print("controls using a pixel pair, triple", selected[-1], selected[1])


def random_seed_check():
    """Count products of nonsquares with prescribed exponents in small cyclic groups."""
    checked = 0
    for order in (8, 24, 32, 48):
        for arity in (2, 3):
            odd = range(1, order, 2)
            draws = np.array(list(product(odd, repeat=arity)), dtype=np.int64)
            for exponents in product(range(-2, 3), repeat=arity):
                if not any(exponents):
                    continue
                observed = np.bincount((draws @ exponents) % order, minlength=order)
                divisor = gcd(order, *(2*e for e in exponents))
                supported = (np.arange(order)-sum(exponents)) % divisor == 0
                assert np.array_equal(observed*order, supported*(len(draws)*divisor))
                assert divisor <= 2*gcd(order, *exponents)
                checked += 1
    print("exact nonsquare product distributions", checked)


def width(count):
    return count*BITS-55*min(J, count*(count-1)//2)


def limits(pairs):
    assert 2*J < LAST and R > (2*J+1).bit_length()
    assert (2 << (2*B))-J*J > (1 << 26)+1 and B == 27
    count = 0
    signs = Counter()
    for _, labels in remaining_labels():
        count += len(labels)
        for j in (int(labels[0]), int(labels[len(labels)//2]), int(labels[-1])):
            signs.update(pixel_sign(R, B, j, a)*pixel_sign(R, B, j, c) for a, c in pairs)
    print("full-size pairing signs negative, positive, zero", signs[-1], signs[1], signs[0])
    assert count == 13_075_787 < 1 << 24
    # The fraction lost grows up to the crossover and decreases afterwards.
    cross = (1+isqrt(1+8*J))//2
    for k in (cross, cross+1):
        assert 10000*width(k) > 9983*k*(2*R+2*B+1)
    assert LAST+2 < 1 << 29
    print("minimum full pool bits and decimal TB", width(count), width(count)/8e12)
    annual = 320_000_000_000*8*365*24*3600
    for depth, cap in ((R-1024-64, 1463), (BITS-2-64-1024, 731), (2*R-1, 731)):
        assert width(cap)*depth <= annual < width(cap+1)*depth
        print("depth, one-year cap, full pool years, 4.46M-label years",
              depth, cap, width(count)*depth/annual, width(4_460_000)*depth/annual)
    # Union bounds over labels, independent seed choices and predetermined targets.
    pair, triple = 166_096_250, 110_730_830
    assert 10+7*pair < 10*(1 << 27)  # ln(2) < 0.7
    assert 24+2*32+64+31+2*pair-BITS == -129
    assert 24+3*32+64+7+3*triple-BITS == -131
    print("pixel-seed sum of absolute indices excluded", (BITS-1)//29)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    ctx.threads = 1
    start = process_time()
    pairs = [(row[1], row[2]) for row, left, right, _ in viewer_pairs(4) if left and right]
    assert len(pairs) == 154 and (522_463_679, 522_987_967) in pairs
    check_batches(pairs)
    random_seed_check()
    limits(pairs)
    print("CPU seconds", round(process_time()-start, 3))
