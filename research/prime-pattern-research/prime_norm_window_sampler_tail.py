"""RMS obstruction for sparse periodic approximations of signed block scores.

Fix a nonzero slope, a dyadic stride and arbitrary unit phases before the
uniform start. Allow the approximant to choose periods after rounding.
All reduced denominator modes through the sieve level supported on primes
of the chosen periods are free. Products introducing larger frequencies
and nonlinear postprocessing are outside this linear comparison.
"""

from collections import Counter
from math import gcd, pi

import numpy as np
from flint import arb, ctx

from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS, WHEEL_BITS, weights
from prime_norm_window_sampler_fft import small_weights


def physical(bits, level):
    """Lower norm on good modes, then charge adaptive removals and rounding."""
    two = arb(2)
    width = two**bits
    logz = level*two.log()
    logwheel = WHEEL_BITS*two.log()
    assert logwheel*(1+logwheel) < 207
    assert bits <= 21 and level <= LEVEL_BITS
    gram_error = (1+2*logz)*two**(2*level-START_BITS)
    assert gram_error < two**-170

    def product(cut, budget):
        # Small primes by Rosser-Schoenfeld, then at most budget/cut larger primes.
        t = cut*two.log()
        return arb('1.782')*(t+1/(2*t))*(budget/(cut*two**cut)).exp()

    # M includes the slope and every prime through 2^29.
    density = 1/product(29, START_BITS)
    assert density > arb('.0274')
    smooth = 1-207/(262144*two.log())
    assert smooth > arb('.998')
    # Remove nonsquarefree b, replace 1/b by phi(b)/b^2, remove b <= 2^100.
    mass = density*(logz-262144*two.log())*(1-2*two**-29)-71
    assert mass > 0
    # Off-diagonal energy correction <= width^2 since the gaps are units.
    change = width/two**50
    target = (width*(1-change)*mass).sqrt()*smooth/(arb('.041')*(1+logz))

    # All modes supported by the union of selected prime supports are allowed.
    covered = product(100, two**67*level)
    coefficient = product(29, level)
    assert covered < 124 and coefficient < 37
    # The same coefficient bound covers Liouville's extra reciprocal square sum.
    assert (1+two**(-WHEEL_BITS))/arb('.04') < coefficient
    removed = (width*(1+change)*covered).sqrt()*coefficient/logz

    # Pairwise independent rounding, in raw units of 2^-24.
    sigma = (width*(1+change)*(1+logz)/4).sqrt()*two**-24
    bias = (width*(1+change)*(1+logz)**3).sqrt()*two**-114
    assert bias < two**-60
    rms = (1-gram_error).sqrt()*(target-bias-removed*(removed+sigma)/target)
    assert rms > arb('.65')
    print('block, level, ideal lower, removed upper, noise upper, RMS lower',
          bits, level, *map(float, (target, removed, sigma, rms)))


def supported(b, product):
    """Whether every prime of b occurs in the allowed periods."""
    while (common := gcd(b, product)) > 1:
        b //= common
    return b == 1


def toy():
    level, step, length = 32, 6, 2**15
    raw = weights(step, level)
    mu, phi = small_weights(level)
    bases = np.array(list(raw))
    transfer = (bases[:, None] % bases == 0)/bases[:, None]
    # Give all periods through 7 and one adaptive period through the level.
    allowed = np.unique([[supported(int(b), 210*d) for b in bases]
                         for d in range(1, level+1)], axis=0)
    assert supported(25, 30) and not supported(77, 30*7)
    assert supported(77, 30*7*11)
    # Exhaust the toy affine seeds. Keep three high bits of each residue.
    grid, scale = 8, 32
    modulus = grid*level
    alpha, beta = np.indices((modulus, modulus)).reshape(2, -1)
    draws = (alpha[:, None]*bases+beta[:, None]) % modulus//level
    stats = Counter()
    worst = 0.
    for y, stride in ((1, 1), (5, 2), (7, 4), (35, 1)):
        slots = 3+stride*np.arange(4)
        phases = np.exp(2j*pi*(slots/8+3*slots**2/64))
        start = np.arange(length)
        direct = np.zeros((length, len(bases)), dtype=complex)
        modes = np.zeros_like(direct)
        energy = np.zeros(len(bases))
        good = (bases > 1) & (np.gcd(bases, y) == 1)
        for j, modulus_b in enumerate(bases):
            sites = np.arange(modulus_b)
            labels = 13+step*(sites[:, None]+y*slots)
            samples = ((labels % modulus_b) == 0) @ phases
            direct[:, j] = samples[start % modulus_b]
            primitive = sites[np.gcd(sites, modulus_b) == 1]
            wave = np.exp(2j*pi*primitive[:, None]*(labels[0] % modulus_b)/modulus_b)
            strengths = wave @ phases
            energy[j] = np.linalg.norm(strengths)**2
            if good[j]:
                expected = 4*phi[modulus_b]+mu[modulus_b]*(abs(sum(phases))**2-4)
                assert abs(energy[j]-expected) < 1e-9
                stats['unit-gap energies'] += 1
            frequencies = np.zeros(modulus_b, dtype=complex)
            frequencies[step*primitive % modulus_b] = strengths
            modes[:, j] = (modulus_b*np.fft.ifft(frequencies))[start % modulus_b]
        worst = max(worst, float(np.max(abs(modes @ transfer.T-direct))))
        assert worst < 1e-10
        loss = level**2*(1+2*np.log(level))/length
        gram = modes.conj().T @ modes/length
        lower = gram-(1-loss)*np.diag(energy)
        assert np.linalg.eigvalsh(lower)[0] > -1e-9
        stats['finite Gram bounds'] += 1
        for mobius in (False, True):
            values = [value if not mobius or mu[b] else 0 for b, value in raw.items()]
            # The Möbius version rounds magnitudes before applying the sign.
            inputs = [abs(v) for v in values] if mobius else values
            scaled = np.array([int(grid*scale*v//1) for v in inputs])
            floors, fraction = np.divmod(scaled, grid)
            rounded = (floors+(draws < fraction))/scale
            if mobius:
                rounded *= np.sign(np.array(values, dtype=float))
            ideal = np.array(values, dtype=float) @ transfer
            tested = rounded @ transfer
            if mobius:
                assert all(abs(ideal[j]) < 1e-12 for j, b in enumerate(bases) if not mu[b])
            else:
                assert abs(ideal[list(bases).index(25)]) > .001
            norm = energy*good
            target = np.sqrt(np.sum(norm*ideal**2))
            removed = np.sqrt(np.max(allowed @ (norm*ideal**2)))
            mean = tested.mean(axis=0)
            noise = np.sqrt(np.sum(norm*tested.var(axis=0)))
            bias = np.sqrt(np.sum(norm*(mean-ideal)**2))
            assert noise**2 <= np.sum(norm*(transfer**2).sum(axis=0))/(4*scale**2)+1e-10
            choices = np.argmax((tested**2*norm) @ allowed.T, axis=1)
            omitted = tested*(~allowed[choices])
            actual = np.sqrt(np.mean((omitted**2*norm).sum(axis=1)))
            bound = target-bias-removed*(removed+noise)/target
            assert actual+1e-10 >= bound > 0
            stats['adaptive choices'] += len(choices)
            assert len(set(choices)) > 1
            stats['cases with varying winners'] += 1
    # With slope zero this legal linear chirp kills the whole block.
    assert abs(sum(np.exp(2j*pi*np.arange(4)/4))) < 1e-12
    print('toy', dict(stats), 'largest spectral reconstruction error', worst)


if __name__ == '__main__':
    with ctx.workprec(180):
        physical(20, 57_000_000)
        physical(21, LEVEL_BITS)
    toy()
