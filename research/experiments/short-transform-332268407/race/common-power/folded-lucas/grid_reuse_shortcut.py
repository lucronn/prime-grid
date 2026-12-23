"""Odd-power masking of scalar and elliptic order witnesses on the M521 grid."""
from math import log, sqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_reuse_construct import EXPONENT, P, S
from grid_reuse_recognize import M


def constants():
    assert (S, P, EXPONENT, M) == (521, 2**521-1, 318_803, 159_460)
    assert 3*(1+2**88) < 2**90
    assert 4+332_192_815*arb(2).log() < 2**28
    for title, exponent in (("full EC", 2), ("full scalar", 1),
                            ("weakened EC", 2*(EXPONENT-M+1))):
        gap = 166_096_405-S*exponent-90-90-78
        assert gap > 0 and 2**28 > gap
        # A cost <= gap−2 gives advantage less than 1/4.
        print(title, "necessary cost, bit-only reads, 64-bit-only reads",
              gap-1, (gap-2)//57+1, (gap-2)//120+1)


def word_check():
    """Verify both Fourier changes of grid, with arbitrary bit offsets."""
    n = 1297
    grid = np.arange(n)
    checks = 0
    largest = 0
    for width in (1, 2, 4):
        for start in range(n.bit_length()-width+1):
            modulus = 2**(start+width)
            index = np.arange(modulus)
            values = (index >> start) == (2**width-1)
            coeff = np.fft.fft(values)/modulus
            assert sum(abs(coeff)) <= 2+log(modulus)
            flag = values[grid % modulus]
            spectral = np.fft.fft(flag)/n
            largest = max(largest, sum(abs(spectral)))
            assert sum(abs(spectral)) <= (2+log(modulus))*(4+log(n))
            for a in {0, 1, modulus//2, modulus-1}:
                phase = np.exp((2j*np.pi/modulus)*((grid*a) % modulus))
                assert sum(abs(np.fft.fft(phase)/n)) <= 4+log(n)
            assert np.max(abs(np.fft.ifft(coeff*modulus).real[grid % modulus]-flag)) < 1e-11
            checks += 1
    print("Bit windows, largest normalized Fourier L1", checks, largest)


def adaptive(x, proposal, p, chi):
    """A sign picks the bit offset. A second sign uses the word and proposal."""
    first = chi[(x-2) % p].astype(np.int64)
    value = (x*x+first*x+7) % p
    word = (value >> np.where(first > 0, 5, 3)) & 7
    last = chi[((value+word+3)*(proposal+1)) % p].astype(np.int64)
    return 24*(first+1)+3*word+last+1


def variation(code, weights, shifted):
    full = np.bincount(code, weights=weights, minlength=72)
    short = np.bincount(code, weights=shifted, minlength=72)
    return sum(abs(full/full.sum()-short/short.sum()))/2


def tripled(x, p, inverse):
    """Abscissa tripling on y²=x³−x, using p as the infinity marker."""
    r = x*x % p
    a = (r*r+6*r-3) % p
    b = (3*r*r-6*r-1) % p
    ratio = a*inverse[b] % p
    out = x*(ratio*ratio % p) % p
    out[(b == 0) | (x == p)] = p
    return out


def doubled(x, p, inverse):
    r = x*x % p
    denom = 4*x*(r-1) % p
    out = ((r+1)**2 % p)*inverse[denom] % p
    out[denom == 0] = p
    return out


def probe_sums(x, weights, p, chi, shifted):
    """Check centered quadratic and mixed sums with additive phase x."""
    status = chi[(x-2) % p].astype(np.int64)
    status[-1] = 0
    phase = np.exp((2j*np.pi/p)*x)
    for multiplicity, degree in ((weights, 1), (shifted, 9)):
        # The pullbacks of x and x−2 have degree 2d each.
        limit = 16*degree*sqrt(p)+12*degree
        assert abs(np.sum(status*multiplicity)) < limit
        assert abs(np.sum(status*multiplicity*phase)) < limit
        # A square times a nonsquare constant has the same sign after tripling.
        test = (x+3) % p
        c = int(np.flatnonzero(chi == -1)[0])
        flags = chi[(c*(test*test % p)) % p]
        assert np.all(flags[(multiplicity > 0) & (test != 0)] == -1)


def reduced(k, e):
    """Exhaust all rational points and all nonzero scalars, with P=3."""
    p = 1+(k*3**e)**2
    assert fmpz(p).is_prime() and k % 4 == 0 and k.bit_count() == 1
    x = np.arange(p+1, dtype=np.int64)
    chi = np.full(p, -1, dtype=np.int8)
    chi[x*x % p] = 1
    chi[0] = 0
    inverse = np.zeros(p, dtype=np.int64)
    inverse[1:] = np.fromiter((pow(a, -1, p) for a in range(1, p)), np.int64)
    weights = 1+chi[(x*(x*x % p)-x) % p]
    assert weights[-1] == 1 and weights.sum() == p-1
    shifted = np.bincount(tripled(x, p, inverse), weights=weights, minlength=p+1)
    assert shifted.sum() == p-1 and set(np.unique(shifted)) <= {0, 9, 18}
    probe_sums(x, weights, p, chi, shifted)
    q = x
    for _ in range(k.bit_length()-1):
        q = doubled(q, p, inverse)
    penultimate = q
    for _ in range(e-1):
        penultimate = tripled(penultimate, p, inverse)
    full = (penultimate != p) & (tripled(penultimate, p, inverse) == p)
    assert weights[full].sum() == (p-1)*8//9 and shifted[full].sum() == 0
    valid = q != p
    tv_ec = variation(adaptive(x, q, p, chi), weights*valid, shifted*valid)
    assert weights[~valid].sum() == k*k and shifted[~valid].sum() == 9*k*k

    g = x[1:-1]
    cubes = g*g % p*g % p
    shifted_g = np.bincount(cubes, minlength=p)[1:]
    assert set(np.unique(shifted_g)) == {0, 3}
    y = g
    for _ in range(2*(k.bit_length()-1)):
        y = y*y % p
    v = y
    for _ in range(2*e-1):
        v = v*v % p*v % p
    assert (v != 1).sum() == (p-1)*2//3 and shifted_g[v != 1].sum() == 0
    assert np.all(v*v % p*v % p == 1)
    tv_scalar = variation(adaptive(g, y, p, chi), np.ones_like(g), shifted_g)
    print("Prime field, EC valid, full, scalar full, short accept, adaptive TVs",
          p, int(weights[valid].sum()), int(weights[full].sum()), int((v != 1).sum()),
          0, round(float(tv_ec), 6), round(float(tv_scalar), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    started = process_time()
    constants()
    word_check()
    for k, e in ((4, 2), (64, 2), (32, 3)):
        reduced(k, e)
    print("CPU seconds", process_time()-started)
