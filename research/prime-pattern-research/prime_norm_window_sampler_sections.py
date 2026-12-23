"""Finite-start tests of exact modular width and low-rank approximation of signed sums."""

from math import gcd
from random import Random

import numpy as np
from flint import arb, ctx

from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS
from prime_norm_window_sampler_fft import small_weights
from prime_norm_window_sampler_implicit import coefficients, phase_row


def physical(bits, level):
    """Give the approximating matrix arbitrary dependence on slope and rounding seed."""
    two = arb(2)
    width = 2**bits
    logz = level*two.log()
    low = 1_000_000
    high = 54_749_800
    assert high+262_144 < level
    assert (1+2*logz)*two**(2*level-START_BITS) < two**-170
    assert (1+2*high*two.log())*two**(2*high-START_BITS//2) < two**-370
    # Coprime to slope and all primes through 2^29. Discard all small denominators.
    small = arb('.041')*(1+(low+262144)*two.log())/arb('.998')
    mass = arb('.0274')*high*two.log()*(1-two**-28)-small
    norm = (width*(1-two**-29)*mass).sqrt()*arb('.998')/(arb('.041')*(1+logz))
    assert width*37/logz < 8
    assert 2*width**2*(1+logz)**3 < two**124
    # A and B have norm below 2^62. E A minus ideal has norm below 2^-52.
    # Orthogonality costs at most 2^(124-170), the bias at most 2^-52 times ||B||.
    assert 1+two**-170 < arb('1.0000001')
    error = ((norm**2-two**-46-two**(-low+4+999800+62))
             /(arb('1.0000001')*norm)-two**-52)
    assert error > arb('.32')
    print('block bits, level bits, band lower norm, approximate RMS floor',
          bits, level, float(norm), float(error))


def modular_width(matrix, modulus):
    """Count nonzero pivots over Z/2^b by elementary row and column operations."""
    work = [[x % modulus for x in row] for row in matrix]
    count = 0
    while work and work[0]:
        pivots = [(v & -v, i, j) for i, row in enumerate(work) for j, v in enumerate(row) if v]
        if not pivots:
            return count
        divisor, row, col = min(pivots)
        work[0], work[row] = work[row], work[0]
        inverse = pow(work[0][col]//divisor, -1, modulus)
        work[0] = [v*inverse % modulus for v in work[0]]
        for i in range(1, len(work)):
            q = work[i][col]//divisor
            work[i] = [(v-q*w) % modulus
                       for j, (v, w) in enumerate(zip(work[i], work[0])) if j != col]
        work = work[1:]
        count += 1
    return count


def exact_toys():
    rng = Random(510)
    rows = 0
    for level in (8, 16):
        _, table = coefficients(6, level, 5, 12, rng)
        _, phi = small_weights(level)
        width = sum(phi[b] for b in range(1, level+1) if gcd(b, 6) == 1)
        short = 1 << (width.bit_length()-1)
        for slope in (1, 5, 7):
            for digits in (2, 3):
                phase = [x+y for x, y in phase_row(digits, rng)]
                def sample(t):
                    return sum(sign*weight for i, sign in enumerate(phase)
                               for d, weight in table.items() if (13+6*(t+i*slope)) % d == 0)
                isolated = sum(phi[b] for b in table if b > 1 and b*5 > level
                               and phi[b] == b-1 and slope % b)
                for stride in (1, short):
                    matrix = [[sample(a+stride*j) for a in range(short)] for j in range(width)]
                    rank = modular_width(matrix, 2**12)
                    assert rank >= min(isolated, short)
                    rows += 1
    assert modular_width([[2, 0], [0, 4]], 8) == 2
    print('modular Hankel and binary cuts', rows)


def numerical_toys():
    # Check the operator norm bound using primitive tones on both halves.
    side = 256
    level = 16
    mu, _ = small_weights(level)
    rng = Random(991)
    worst = 0.
    samples = 0
    residuals = []
    for slope in (1, 5, 11):
        phases = np.array([complex(x, y) for x, y in phase_row(3, rng)])
        _, table = coefficients(6, level, 8, 18, rng)
        indices = np.arange(side**2)
        target = np.zeros(side**2, complex)
        for i, sign in enumerate(phases):
            for d, weight in table.items():
                first = (-13*pow(6, -1, d)-i*slope) % d
                target[first::d] += sign*weight/256
        target = target.reshape(side, side)/side
        amplitudes = []
        modes = []
        subset = []
        for b in range(1, level+1):
            if gcd(6, b) != 1:
                continue
            coeff = sum(v/(256*d) for d, v in table.items() if d % b == 0)
            if not mu[b]:
                assert not coeff
            for a in range(b):
                if gcd(a, b) == 1:
                    phase = np.exp(2j*np.pi*((a*(13+6*slope*np.arange(8))) % b)/b)
                    amplitudes.append(coeff*(phase @ phases))
                    modes.append((6*a % b)/b)
                    subset.append(b >= 5 and gcd(slope, b) == 1)
        left = np.exp(2j*np.pi*np.outer(np.arange(side), modes))/side**.5
        right = np.exp(2j*np.pi*np.outer(np.arange(side)*side, modes))/side**.5
        amplitudes = np.array(amplitudes)
        reconstructed = (right*amplitudes) @ left.T
        worst = max(worst, np.max(abs(reconstructed-target)))
        # The constant response dominates several short toy rows. Remove it
        # from the tested target and charge one extra rank to the approximation.
        residual = target-amplitudes[0]/side
        band = (right[:, subset]*amplitudes[subset]) @ left[:, subset].T
        bound = max(abs(amplitudes[subset]))*(1+level**2*(1+2*np.log(level))/side)
        op = np.linalg.norm(band, ord=2)
        assert op < bound+1e-10
        singular = np.linalg.svd(target, compute_uv=False)
        for rank in (1, 2, 4, 8):
            correlation = np.vdot(band, residual).real
            lower = (correlation-(rank+1)**.5*op*np.linalg.norm(residual))/np.linalg.norm(band)
            actual = np.linalg.norm(singular[rank:])
            assert lower <= actual+1e-12
            residuals.append((lower, actual))
            samples += 1
    assert worst < 1e-10 and max(q[0] for q in residuals) > 0
    print('singular-value checks, reconstruction error, strongest toy witness',
          samples, worst, max(residuals))


if __name__ == '__main__':
    with ctx.workprec(180):
        for case in ((20, 57_000_000), (20, LEVEL_BITS), (21, LEVEL_BITS)):
            physical(*case)
    exact_toys()
    numerical_toys()
