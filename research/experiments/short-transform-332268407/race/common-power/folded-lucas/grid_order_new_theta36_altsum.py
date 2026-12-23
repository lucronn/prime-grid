"""Coordinate-free two-line reading by a prime and a square."""
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_order_new_theta36_circle import FIELD, K_BITS, LENGTH, N, U, W
from grid_parallel_sqjointcmread import euler
from grid_strip_holdout import small_primes


def hits(start, stride, length, modulus):
    """Positions of one residue on an arithmetic progression, including ties."""
    common = gcd(stride, modulus)
    if start % common:
        return range(0)
    period = modulus//common
    first = -(start//common)*pow(stride//common, -1, period) % period
    return range(first, length, period)


def cube_root(n):
    lo, hi = 0, 1 << ((n.bit_length()+2)//3)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**3 <= n:
            lo = mid
        else:
            hi = mid
    return lo


def full(starts, stride, length):
    top = max(starts)+stride*(length-1)
    cutoff = cube_root(top)
    word = FIELD.zero()
    flags = bytearray(len(starts)*length)
    small = large = 0
    for p in range(13, cutoff+1, 24):
        for j, start in enumerate(starts):
            for i in hits(start, stride, length, p):
                quotient = (start+stride*i)//p
                m = isqrt(quotient)
                if m*m != quotient or not fmpz(p).is_prime():
                    continue
                parity = 0
                while m % p == 0:
                    parity ^= 1
                    m //= p
                if not parity:
                    flags[j*length+i] ^= 1
                    word += U**(j*length+i)
                    small += 1
    for m in range(1, isqrt(top//(cutoff+1))+1, 2):
        if m % 3 == 0:
            continue
        for j, start in enumerate(starts):
            for i in hits(start, stride, length, m*m):
                p = (start+stride*i)//(m*m)
                if p > cutoff and fmpz(p).is_prime():
                    flags[j*length+i] ^= 1
                    word += U**(j*length+i)
                    large += 1
    return word, flags, small, large


def short(starts, stride, length, cutoff):
    """Determine the complete cutoff-smooth part, stopping above cutoff squared."""
    assert min(starts) > cutoff**3
    parts = [1]*(len(starts)*length)
    for p in small_primes(cutoff):
        for j, start in enumerate(starts):
            for i in hits(start, stride, length, p):
                k = j*length+i
                label = start+stride*i
                while label % p == 0 and parts[k] <= cutoff**2:
                    parts[k] *= p
                    label //= p
    flags = bytearray(len(parts))
    word = FIELD.zero()
    ordinary = additional = 0
    for k, part in enumerate(parts):
        if part > cutoff**2 or isqrt(part)**2 != part:
            continue
        j, i = divmod(k, length)
        ordinary += part == 1
        additional += part > 1
        if fmpz((starts[j]+stride*i)//part).is_prime():
            word += U**k
            flags[k] = 1
    return word, flags, ordinary, additional


def bounds():
    # An upper fixed-point product. Each rounding costs less than one unit.
    cutoff = 1 << 24
    scale = 1 << 96
    z = scale
    count = 0
    for p in small_primes(cutoff):
        if p > 19:
            z -= z//p
            count += 1
    V = arb(z, count)/scale
    wheel = tuple(small_primes(19))
    assert W == prod(wheel) and N == 332_192_810
    assert K_BITS == 221_243_920 and 4*cutoff+72 < K_BITS-1000
    ratio = prod(arb(p-1)/p for p in wheel)
    all_squares = arb(2).zeta()*prod(1-arb(p)**-2 for p in wheel)
    tail = ratio/cutoff+arb(0, 256)/cutoff**2
    ordinary = 2*LENGTH*V
    corrected = ordinary*(all_squares-tail)
    assert corrected > 8_000_000
    two = arb(2)
    bt = 2*(1+two**-492)/ratio/((K_BITS-120)*two.log())
    missed = 2*LENGTH*(bt*tail+two**-60+two**(166096419-K_BITS))
    assert missed < arb("3.52e-8")
    print("Cutoff, screen primes, expected ordinary and corrected tests",
          cutoff, count, ordinary.str(14), corrected.str(14))
    print("Test ratio, probability upper enclosure", (corrected/ordinary).str(14),
          missed.str(14))


def controls():
    limit = 1 << 20
    exact = euler(1, limit, 2)
    for stride in (4, 8):
        exact = exact.mul_low(euler(stride, limit, 2), limit)
    rng = Random(2310)
    q, k = 503, 87
    groups, width = 512, 6
    small = large = primes = 0
    counts = {d: [0]*4 for d in (7, 23, 53, 97)}
    for _ in range(groups):
        starts = [1+12*q+24*q*rng.randrange(k, 2*k) for _ in range(2)]
        step = 24*q*rng.randrange(2*k, 3*k)
        labels = [start+step*i for start in starts for i in range(width)]
        assert max(labels) < q**3 and max(labels)//24 < limit
        expected = bytearray(int(exact[n//24]) for n in labels)
        reference = sum((U**k for k, bit in enumerate(expected) if bit), FIELD.zero())
        word, flags, a, b = full(starts, step, width)
        assert flags == expected and word == reference
        small += a
        large += b
        primes += sum(bool(fmpz(n).is_prime()) for n in labels)
        for d, count in counts.items():
            word, bits, ordinary, extra = short(starts, step, width, d)
            # A separate direct sum over the short square multipliers.
            independent = bytearray(any(n % (m*m) == 0 and fmpz(n//(m*m)).is_prime()
                                        for m in range(1, d+1)) for n in labels)
            assert bits == independent
            assert all(bit <= truth for bit, truth in zip(bits, flags, strict=True))
            count[0] += ordinary
            count[1] += extra
            count[2] += sum(flags)-sum(bits)
            count[3] += word != reference
    print("Groups, label visits, primes, marks by prime size",
          groups, 2*groups*width, primes, small, large)
    for d, row in counts.items():
        print("Cut, ordinary, extra, missed marks, differing words", d, *row)
    for n, bit in ((13**3, 0), (13**5, 1), (37*23**2, 1), (37*23**2*5**2, 1)):
        word, flags, _, _ = full([n, n], 24*13*37, 1)
        assert word == bit*(1+U) and flags == bytes([bit, bit])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    bounds()
    controls()
    print("CPU seconds", round(process_time()-started, 3))
