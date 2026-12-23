"""Compute the contribution with even coordinate 1 or -1 mod Q at prize height."""
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_affine_depth import BITS, FACTORS, LEAVES, N, SHRINK, W
from grid_affine_parity import WIDTH, locate, moments
from grid_radial_walk import saved_step
from grid_strip_holdout import small_primes
from principal_factorial_screen import remainder_tree

MULTIPLIERS = (1, 16_777_259, 33_554_467, 67_108_879, 134_217_757)
LIMIT = 1 << 20


def triangular(h, width):
    """For h prime or one, h divides j(j+1) in at most two residue classes."""
    assert h == 1 or (h % 2 and fmpz(h).is_prime())
    last = (isqrt(8*h*(width-1)+1)-1)//2
    indices = sorted(set(range(0, last+1, h)) | set(range(h-1, last+1, h)))
    return [(j*(j+1)//(2*h), 2*j+1) for j in indices]


def small():
    # On an ordinary fresh line, even the larger class with x divisible
    # by Q is rare. There are two roots of one per odd prime of Q.
    scale_bits = (BITS-1)*LEAVES+(W//2).bit_length()-1
    factors = LEAVES+len(FACTORS)-1
    assert 48/0.98 < 64
    assert scale_bits-factors-6-(WIDTH.bit_length()-1) == 110_515_453
    count = 0
    for scale in (65, 85, 105):
        even = 1+scale*(scale % 4)
        for h in (1, 3, 11):
            for width in (1, 8, 32):
                first = scale**2+even**2
                step = 8*scale**2*h
                assert first+step*(width-1) < (scale**2-even)**2
                expected = []
                for i in range(width):
                    n = first+i*step
                    for y in range(2, isqrt(n)+1, 4):
                        if y % scale not in (1, scale-1):
                            continue
                        x = isqrt(n-y*y)
                        if x*x+y*y == n and gcd(x, y) == 1:
                            expected.append(i)
                actual = [i for i, u in triangular(h, width) if gcd(even, u) == 1]
                assert actual == expected
                count += width
    print("Small slice labels", count)


def inputs():
    scale = saved_step()*(W//2)
    root = fmpz(1) << (N//2)
    assert N % 2 == 0
    k = root//scale+1
    k += (scale-k) % 4
    even = 1+scale*k
    assert root < even <= root+4*scale+1 and even % 4 == 2
    square = scale**2
    first = square+even**2
    step = 8*square
    top = first+step*((WIDTH-1)*max(MULTIPLIERS))
    assert root**2 < first < top < 2*root**2
    assert 2*root < square-even
    start = (scale*(1+k*k)+2*k-4)//8
    assert first == 1+4*scale+8*scale*start
    assert 8*scale*(start-1) > root**2
    assert max(MULTIPLIERS)*step*(WIDTH*SHRINK) < root**2
    print("Scale bits, first and last label bits", scale.bit_length(),
          first.bit_length(), top.bit_length())
    return scale, even, first, step


def full():
    start = process_time()
    scale, even, first, step = inputs()
    labels = {h: triangular(h, WIDTH) for h in MULTIPLIERS}
    # Reduce the even coordinate once for all coprimality checks.
    period = fmpz.primorial_ui(labels[1][-1][1])
    period *= prod(u for h in MULTIPLIERS[1:] for _, u in labels[h])
    remainder = int(even % period)
    marks = {h: [i for i, u in pairs if gcd(u, remainder) == 1]
             for h, pairs in labels.items()}
    for h, pairs in labels.items():
        for i, u in (pairs[0], pairs[-1]):
            assert u*u == 1+8*h*i
            assert (scale*u)**2+even**2 == first+step*(h*i)
            assert (even.gcd(u) == 1) == (i in marks[h])
    print("Setup and full-width identities CPU seconds", round(process_time()-start, 3))
    del scale, even
    primes = [p for p in small_primes(LIMIT) if p > 19]
    powers = []
    for p in primes:
        power = p
        while power*p < 2**62:
            power *= p
        powers.append(power)
    residues = remainder_tree(powers, first).tolist()
    strides = remainder_tree(powers, step).tolist()
    # Screen against the affine labels themselves, before using triangle positions.
    keep = np.ones(WIDTH, dtype=bool)
    for p, power, a, b in zip(primes, powers, residues, strides, strict=True):
        offset = -a*pow(b, -1, power) % power
        # A prime power at this height with base p would lie in that class.
        assert offset >= WIDTH
        keep[offset % p::p] = False
    assert int(keep.sum()) == 15_895_594
    print("All positions, survivors at h=1", WIDTH, int(keep.sum()))
    first_divisor = next(p for p, a in zip(primes, residues, strict=True) if a % p == 0)
    assert first_divisor == 109 and first % first_divisor == 0
    print("First label, small divisor", first_divisor)
    # Check the row by the two roots of (2j+1)^2 = -Y^2/Q^2 mod p.
    good = np.ones(len(labels[1]), dtype=bool)
    for p, a, b in zip(primes, residues, strides, strict=True):
        rhs = (1-8*a*pow(b, -1, p)) % p
        if rhs and p % 4 == 3:
            continue
        root = int(fmpz(rhs).sqrtmod(p))
        assert root**2 % p == rhs
        for sign in (-1, 1):
            j = (sign*root-1)*((p+1)//2) % p
            good[j::p] = False
    assert np.array_equal(good, keep[[i for i, _ in labels[1]]])
    assert int(good.sum()) == 2944 and len(marks[1]) == 11094
    product = fmpz.primorial_ui(LIMIT)
    for h, positions in marks.items():
        words = moments(positions)
        decoded = locate(words, WIDTH)
        if len(positions) <= 3:
            assert decoded == positions
        if h == 1:
            live = [i for i in positions if keep[i]]
            for i in (live[0], next(i for i in positions if not keep[i])):
                assert ((first+step*i).gcd(product) == 1) == bool(keep[i])
        else:
            live = [i for i in positions if all((a+b*(i*h)) % p
                    for p, a, b in zip(primes, residues, strides, strict=True))]
            for i in set(positions)-set(live):
                assert any((a+b*(i*h)) % p == 0 and (a+b*(i*h)) % power
                           for p, power, a, b in zip(primes, powers, residues, strides, strict=True))
            print("Primitive indices surviving the screen", live)
        print("Contribution after removing known cancellations", moments(live))
        print("h, pairs, primitive, words, decoded, surviving primitive",
              h, len(labels[h]), len(positions), words, decoded, len(live))
    print("Full control CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    small()
    full()
