"""Bounds for arbitrary numerator weights in the prime-grid Fourier sampler."""
from fractions import Fraction
from itertools import combinations
from math import ceil, gcd, log, sqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_select_fourier import N, reduced_grid


def difference_count(frequencies, size, gap):
    """Maximum occupancy among nonzero ordered differences in arcs of size gap/size."""
    delta = Fraction(gap, size)
    differences = sorted((x-y) % 1 for x in frequencies for y in frequencies if x != y)
    assert min(differences) > delta and max(differences) < 1-delta
    left = maximum = 0
    for right, x in enumerate(differences):
        while x-differences[left] >= delta:
            left += 1
        maximum = max(maximum, right-left+1)
    for color in range(maximum):
        group = differences[color::maximum]
        assert all(y-x >= delta for x, y in zip(group, group[1:]))
        assert group[0]+1-group[-1] >= delta
    return maximum


def prime_gram(mask, frequencies):
    """Gram matrix on prime rows, normalized by the full block length."""
    phases = np.outer(np.flatnonzero(mask), np.array(frequencies, dtype=float))
    waves = np.exp(2j*np.pi*phases)/sqrt(len(mask))
    return waves.conj().T @ waves


def periodic_check(mask, step):
    """Three overlapping periods with fractional cover weights one half."""
    frequencies = [Fraction(0), Fraction(1, 3), Fraction(1, 5), Fraction(1, 7)]
    positions = np.flatnonzero(mask)
    bound = 0
    for period in (15, 21, 35):
        group = [x for x in frequencies if period % x.denominator == 0]
        count = np.bincount(positions % period).max()
        length = ceil(len(mask)/period)
        modulus = step*period
        assert count <= 2*modulus*length/(int(fmpz(modulus).euler_phi())*log(length))
        cost = period*count/len(mask)
        assert np.linalg.eigvalsh(prime_gram(mask, group))[-1] <= cost+1e-12
        bound += cost/2
    # Translation changes the phase but leaves the prime-row Gram matrix unchanged.
    shifted = [(x+Fraction(1, 13)) % 1 for x in frequencies]
    matrix = prime_gram(mask, frequencies)
    assert np.max(np.abs(matrix-prime_gram(mask, shifted))) < 1e-11
    peak = np.linalg.eigvalsh(matrix)[-1]
    assert peak <= bound+1e-12
    return peak, bound


def reduced_checks():
    _, step, primes = reduced_grid()
    catalog = [Fraction(a, d) for d in range(1, 8) if gcd(d, step) == 1
               for a in range(d) if gcd(a, d) == 1]
    assert len(catalog) == 13
    choices = list(combinations(range(len(catalog)), 3))
    counts = [difference_count([catalog[i] for i in group], 4096, 16)
              for group in choices]
    print("Triples, single and repeated differences", len(choices),
          counts.count(1), len(choices)-counts.count(1))
    for mask in primes.reshape(-1, 4096):
        matrix = prime_gram(mask, catalog)
        density = mask.mean()
        assert np.max(np.abs(matrix.diagonal()-density)) < 1e-12
        assert np.linalg.eigvalsh(matrix)[-1] <= 1+49/len(mask)
        maximum = 0.0
        for indices, r in zip(choices, counts, strict=True):
            block = matrix[np.ix_(indices, indices)]
            # The largest eigenvalue optimizes over all complex weights and all trims.
            peak = np.linalg.eigvalsh(block)[-1]
            assert peak <= density+sqrt(density*(1+1/16)*r)+1e-12
            maximum = max(maximum, peak)
        print("Raw, best triple, periodic optimum, fractional upper",
              density, maximum, *periodic_check(mask, step))


def arithmetic():
    two = arb(2)
    ln2 = two.log()
    distortion = 1+two**-492
    raw = 2*distortion*(1+two**-48)/(N*ln2)
    threshold = arb("0.048")

    def success(ideal, fresh=False):
        rate = ((ideal.sqrt()+two**-52)**2)/(1-two**-132)
        return 1-(1-two**-38 if fresh else 1)*(1-rate)**14

    def difference_cap(density, count):
        return density+(density*(1+two**-80)*count).sqrt()

    for count in (1, 268637, 268638):
        bound = success(difference_cap(raw, count), fresh=True)
        print("Uniform block, difference count and 14-draw upper", count, bound)
        assert (bound < arb("0.5") if count <= 268637 else bound > arb("0.5"))
    assert success(threshold) < arb("0.497754")
    print("14-draw bound at ideal threshold", success(threshold))
    print("Full interval maximum binary width", N-511*216_697-1)
    for b, clusters, thin_bits in ((110_600_000, 57018, 130), (16_146_276, 9300, 1024)):
        w = 2*b+160
        density = 4*distortion/(w*ln2)
        z = ((b+1)*ln2).log()
        ratio = arb.const_euler().exp()*z+arb("2.51")/z
        cost = 2*distortion*ratio*(1+two**(b-w))/((w-b)*ln2)
        assert success(cost*clusters) < arb("0.5") < success(cost*(clusters+1))
        print("b, arbitrary block raw, period cost, clusters excluded", b, density, cost, clusters)
        if b == 110_600_000:
            assert success(difference_cap(density, 89440)) < arb("0.5")
        # Use the Bernoulli superset with inclusion probability twice the sampling rate.
        for loss in sorted({130, thin_bits}):
            log_factor = (1-threshold.log())/ln2+2-loss
            log_risk = arb(5).log()/ln2+w+(threshold/density)*log_factor
            all_blocks = log_risk+(N-511*216_697-1-w)
            print("Thinning bits, log2 risk per block and over all aligned blocks",
                  loss, log_risk, all_blocks)
            assert log_risk < -500_000
            if loss == thin_bits:
                assert all_blocks < (-3_330_000 if b == 110_600_000 else -51_480_000)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    reduced_checks()
    arithmetic()
    print("CPU seconds", round(process_time()-start, 3))
