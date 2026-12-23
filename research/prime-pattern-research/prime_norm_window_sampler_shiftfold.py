"""Interval bounds and a finite-grid check for separated signed row estimates."""

from math import gcd

import numpy as np
from flint import arb, ctx

from prime_norm_window_sampler_bulk import START_BITS, WHEEL_BITS
from prime_norm_window_sampler_dither import LEVEL, PREFIX, SEED, threshold, weight, zero_mode
from prime_norm_window_sampler_fft import small_weights
from prime_norm_window_sampler_occupancy import V_MAX, V_MIN, WIDTH


def separation(stride, cutoff_bits, rank_bits, target, floor):
    two = arb(2)
    ln2 = two.log()
    length = LEVEL*ln2
    wheel = 2**WHEEL_BITS
    size = WIDTH-1
    assert WIDTH < wheel and LEVEL % stride == 0
    g = (two**-WHEEL_BITS).exp()*(1+251/length)
    g_min = arb(V_MIN)*length
    g_max = arb(V_MAX)*length*g
    tail = 1-(cutoff_bits*ln2+251)*(two**-WHEEL_BITS).exp()/length
    # The untwisted coefficient estimate alone suffices.
    bias = (1+1/length)*(1-1/g).sqrt()+1/length
    bias += (1+arb.const_euler())*arb(V_MAX)*zero_mode(g)
    drift = two**-SEED+2/(stride*ln2*two**PREFIX)
    rounding = g_max*drift*arb(V_MAX)*(length+251)/(LEVEL//stride)
    epsilon = arb('.00473')
    assert rounding < arb('2.69e-14')
    assert bias < arb('.004719') and bias*g.sqrt()+rounding < epsilon
    assert (arb(LEVEL)/(WHEEL_BITS*wheel)).exp() < 256
    eta = two**(2*LEVEL-START_BITS)*(1+2*length)
    formal = WIDTH*(1+length)**arb('1.5')
    assert eta < two**-896000 and formal < two**56
    # Both errors are in units of the formal witness Frobenius norm.
    clipping = (2*eta+eta**2)*formal
    op = (1+eta)*size*two**(8-cutoff_bits)/g_min
    projection = two**(57+rank_bits//2)*op/(size*tail/g_max).sqrt()
    assert rank_bits % 2 == 0 and clipping+projection < two**-100
    bound = (size/g_max).sqrt()*(tail.sqrt()-epsilon)/(1+eta)-two**-100
    assert bound > arb(floor) > 1/arb(target)
    print('stride, cutoff bits, rank bits, tail, rounding, RMS floor',
          stride, cutoff_bits, rank_bits, *map(float, (tail, rounding, bound)))


def toy():
    """Compare direct scores, the two-axis expansion and the best rank-one fit."""
    modulus, offset, length, level, stride = 6, 17, 256, 16, 2
    mu, phi = small_weights(level)
    den = [b for b in range(1, level+1) if gcd(b, modulus) == 1 and mu[b]]
    total = sum(1/phi[b] for b in den)
    pairs = [(a, b) for b in den for a in range(b) if gcd(a, b) == 1]
    index = {pair: k for k, pair in enumerate(pairs)}
    grid = np.arange(length)
    tones = np.array([(modulus*a % b)/b for a, b in pairs])
    frame = np.exp(2j*np.pi*np.outer(grid, tones))/np.sqrt(length)
    tail = sum(1/phi[b] for b in den if b > 5)/total
    lowers, errors = [], []
    for step in range(8):
        seed = step << (SEED-3)
        shift, lead = threshold(seed, stride)
        coeff = {d: mu[d]*weight(d, stride, 2, shift, lead)/2 for d in den}
        tonescore = {b: sum(coeff[d]/d for d in den if d % b == 0) for b in den}
        signs = (1, -1, 1, -1) if step % 2 else (1, 1, -1, -1)
        score = np.zeros((length, length))
        witness = np.zeros_like(score)
        matrix = np.zeros((len(pairs), len(pairs)), complex)
        test = np.zeros_like(matrix)
        for slot, sign in enumerate(signs):
            values = offset+modulus*(grid[:, None]+slot*grid)
            for b in den:
                divisible = values % b == 0
                score += sign*coeff[b]*divisible
                if slot and b > 5:
                    # All nontrivial denominators in this toy are prime.
                    assert phi[b] == b-1
                    witness += sign*mu[b]*(b*divisible-1)/(total*phi[b])
            for row, (a, b) in enumerate(pairs):
                col = index[(slot*a % b, b)] if slot else index[(0, 1)]
                phase = sign*np.exp(2j*np.pi*((a*offset) % b)/b)
                matrix[row, col] += phase*tonescore[b]
                if slot and b > 5:
                    test[row, col] += phase*mu[b]/(total*phi[b])
        score /= length
        witness /= length
        assert np.max(abs(frame@matrix@frame.T-score)) < 1e-13
        assert np.max(abs(frame@test@frame.T-witness)) < 1e-13
        assert abs(np.linalg.norm(test)**2-3*tail/total) < 1e-13
        pairing = 3*sum(tonescore[b]*mu[b] for b in den if b > 5)/total
        assert abs(np.vdot(matrix, test)-pairing) < 1e-13
        lower = (np.vdot(score, witness)-np.linalg.norm(score)*np.linalg.norm(witness, 2))
        lower /= np.linalg.norm(witness)
        error = np.linalg.norm(np.linalg.svd(score, compute_uv=False)[1:])
        assert lower <= error+1e-13
        lowers.append(lower)
        errors.append(error)
    assert np.mean(lowers) > 0
    print('toy shifts, mean witnessed bound, mean best rank-one RMS',
          len(lowers), np.mean(lowers), np.mean(errors))


if __name__ == '__main__':
    ctx.prec = 192
    separation(13, 96_000_000, 190_000_000, 32, '.03530173')
    separation(26, 108_900_000, 217_000_000, 512, '.00336598')
    toy()
