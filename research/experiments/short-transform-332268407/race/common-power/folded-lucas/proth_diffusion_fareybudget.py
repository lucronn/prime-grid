"""Cutoff and sparse-sampling ceilings for the determinant-58 pool."""

from itertools import combinations, product
from math import lcm
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_fareypool import FIRST, LIMIT, SIZE, U
from proth_diffusion_squarerange import prime_table


REMAINING = 19_611_146
ATTEMPTS = (365*86400-1000)//2_300_000-1
DEPTH = 60
MAX_BITS = 2*U+1+63


def chi(n):
    return int(fmpz(-58).jacobi(n)) if n % 2 else 0


def coefficients():
    """Test the character bounds and both convolution identities on a finite range."""
    total = peak = 0
    for j in range(1, 233):
        assert chi(j) == chi(j+232)
        total += chi(j)
        peak = max(peak, abs(total))
    assert total == 0 and peak == 8
    limit = 4096
    a = [0]*(limit+1)
    for d in range(1, limit+1):
        value = chi(d)
        for multiple in range(d, limit+1, d):
            a[multiple] += value
    table = prime_table(limit)
    weights = [1]*(limit+1)
    for p in range(2, limit+1):
        if p != 2 and (p % 2 == 0 or table[p] != p):
            continue
        q = p
        value = chi(p)
        while q <= limit:
            for n in range(q, limit+1, q):
                weights[n] *= p**((1+value)*a[n//q])
            q *= p
            value *= chi(p)
    assert all(a[n] >= 0 and n**a[n] == weights[n] for n in range(1, limit+1))
    print("Period total, maximum absolute sum, coefficient checks", total, peak, limit)


def local_product():
    """Finite product and direct comparison with one additional octave."""
    table = prime_table(2*LIMIT)
    initial = arb(2)
    octave = arb(1)
    direct = arb(1)
    for p in range(3, 2*LIMIT, 2):
        if table[p] != p:
            continue
        sign = chi(p)
        factor = arb(p)**2/((p-1)*(p-sign))
        if p < LIMIT:
            initial *= factor
        else:
            octave *= factor
            if sign == 1:
                direct *= arb(p-1)/(p-3)
    assert initial > arb("8.6586269641")
    assert direct < octave*(arb(4)/LIMIT).exp()
    print("M(B), direct gain, one-octave upper",
          *(x.str(15) for x in (initial, direct, octave*(arb(4)/LIMIT).exp())))
    return initial


def bounds(initial):
    """Two certified upper estimates for the split-prime sieve gain."""
    assert ATTEMPTS == 12
    L = 2*arb.pi()/arb(232).sqrt()
    assert 1+462/L < 1200
    factor = (arb(4)/LIMIT).exp()/initial
    v = arb(1125)/10**10
    central = arb(7153)/(4000*REMAINING)
    collision = arb(528)/(2**64-1)
    for bits in (64, 160, 1024, 10_000, 1_000_000, 6_293_000, 8_478_000,
                 10_460_000, 166_096_435):
        y = bits*arb(2).log()
        tilt = arb(1).exp()*(2*y+8)*(L+16/((2*y+7)*arb(1).exp()))
        error = 2400/y+arb(8)/(2**32-1)
        harmonic = y*L*(arb.const_euler()+error).exp()
        gain = factor*min(tilt, harmonic)
        if bits == 166_096_435:
            assert central*gain < 1
            print("Full-depth survival lower, central prior", (1/gain).str(13), central.str(13))
            continue
        union = ATTEMPTS*v*gain
        modeled = 1-(1-v*gain)**ATTEMPTS+collision
        nominal = 1-(1-central*gain)**ATTEMPTS+collision
        print("Bits, gain, union, unit comparison, central",
              bits, *(x.str(13) for x in (gain, union, modeled, nominal)))
        if bits == 160:
            extra = arb(2*SIZE)*2**100/2**160
            assert union+extra < arb("0.000042685")
            print("Including arbitrary nonsmooth rows", (union+extra).str(14))
        if bits == 6_293_000:
            assert union < arb("0.499963")
        if bits == 8_478_000:
            assert modeled < arb("0.499975")
        if bits == 10_460_000:
            assert nominal < arb("0.499956")


def coupling():
    """Count shared-unit patterns and compare to independent masks by exact integers."""
    checks = 0
    for p in (31, 59, 61, 67, 83, 89, 127):
        if chi(p) != 1:
            continue
        for subset in combinations((1, 2, 3, 4, 5, 6), 4):
            counts = [0]*16
            for z in range(1, p):
                mask = sum(1 << i for i, s in enumerate(subset)
                           if (1+58*(z*s)**2) % p == 0)
                counts[mask] += 1
            assert counts[0] == p-9 and all(counts[1 << i] == 2 for i in range(4))
            differences = []
            for mask, count in enumerate(counts):
                j = mask.bit_count()
                differences.append(count*(p-1)**3-2**j*(p-3)**(4-j))
            assert sum(differences) == 0
            assert sum(max(0, d) for d in differences) <= 4*3*4*(p-1)**2
            checks += 1
    assert checks > 0
    print("Exact shared-mask checks", checks)


def sparse():
    """Directly check the CRT progression against square tables, including even powers."""
    assert 29*(FIRST+6*(SIZE-1))**2 < 2**63
    cap = 7
    modulus = lcm(*range(1, cap+1, 2))
    tests = [*range(3, cap+1, 2), 2**12]
    squares = {d: {a*a % d for a in range(d)} for d in tests}
    labels = hits = 0
    for u, t, s in product(range(19, 23), range(3), (1, 7, 3073)):
        limit = 2**(u-4)
        width = 2**(2*t+4)
        residue = ((-1-29*2**(2*t+1)) % 8)*2**(2*t+1)
        step = width*modulus
        first = modulus*(residue*pow(modulus, -1, width) % width)
        offsets = range(first, limit+1, step)
        assert len(offsets) >= limit//step > 0
        for a in offsets:
            value = (s << (u-1))**2-a*(29*a+1)//2
            assert value > 0 and value % (8*4**t) == 4**t
            assert all(value % d in squares[d] for d in tests)
            hits += 1
        labels += 1
    omega = (MAX_BITS-1)//17
    dyadic = U-2*(DEPTH-1)-8
    gap = dyadic-2**27-omega-26-100
    assert gap == 12_337_666
    print("CRT settings, offsets, maximum multiplicity, probability exponent",
          labels, hits, omega, -gap)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    coefficients()
    coupling()
    sparse()
    bounds(local_product())
    print("CPU seconds", round(process_time()-start, 4))
