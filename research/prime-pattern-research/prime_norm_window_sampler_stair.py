"""A shared integer logarithm staircase for the straight-line Möbius sampler."""

from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction
from math import gcd, lcm
from random import Random

import numpy as np
from flint import arb, ctx

from prime_norm_prefix import LOSS
from prime_norm_window_sampler import calendar, prime_density
from prime_norm_window_sampler_blocks import tilted
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS, energy_bound
from prime_norm_window_sampler_fft import small_weights
from prime_norm_window_sampler_implicit import phase_row
from prime_norm_window_turns import proof, trial


UNIT = 2**21
MANTISSA = 2**24
SEGMENTS = 1024
PIECE = MANTISSA//SEGMENTS
TABLE_SCALE = 2**29
DENOMINATOR = PIECE*(TABLE_SCALE//UNIT)
SHORT_LEVEL = 57_000_000


def nearest(value):
    rounded = (value+arb('.5')).floor().unique_fmpz()
    assert rounded is not None
    return int(rounded)


def lookup():
    ln2 = arb(2).log()
    gamma = -arb(1).digamma()
    offset = nearest(UNIT*gamma/ln2)
    table = [nearest(TABLE_SCALE*(1+arb(j)/SEGMENTS).log()/ln2)
             for j in range(SEGMENTS+1)]
    assert table[0] == 0 and table[-1] == TABLE_SCALE
    assert all(0 < right-left < DENOMINATOR for left, right in zip(table, table[1:]))
    return offset, table


def fractional_code(h, table):
    j, t = divmod(h, PIECE)
    value = PIECE*table[j]+t*(table[j+1]-table[j])
    return (value+DENOMINATOR//2)//DENOMINATOR


def cutoff(q, table):
    """First mantissa with code at least q, via the inverse affine piece."""
    threshold = q*DENOMINATOR-DENOMINATOR//2
    j = bisect_left(table, (threshold+PIECE-1)//PIECE)-1
    slope = table[j+1]-table[j]
    return j*PIECE+(threshold-PIECE*table[j]+slope-1)//slope


def coordinates(d):
    exponent = d.bit_length()-1
    return exponent, ((d*MANTISSA) >> exponent)-MANTISSA


def octave(scale, shift, word, table):
    """Base at exponent zero and the common mantissa cuts for one shift word."""
    modulus = 1 << shift
    base, residue = divmod(scale+word, modulus)
    cuts = [cutoff(q, table) for q in range(residue+1, UNIT+1, modulus)]
    return base, cuts


def check_inverse(table, offset):
    stats = Counter()
    rng = Random(3713)
    for bits, shift in ((10, 13), (17, 14)):
        scale = bits*UNIT+offset
        for word in (0, 1, (1 << shift)-1, rng.randrange(1 << shift)):
            base, cuts = octave(scale, shift, word, table)
            assert len(cuts) == UNIT >> shift and len(set(cuts)) == len(cuts)
            for j, h in enumerate(cuts, 1):
                for side in (-1, 0):
                    code = fractional_code(h+side, table)
                    assert (scale-code+word) >> shift == base-j-int(side)
                    stats['cut sides'] += 1
                    if not side:
                        assert bisect_left(cuts, h) != bisect_right(cuts, h)
                        stats['wrong tie'] += 1
            for d in range(1, 1 << bits):
                exponent, h = coordinates(d)
                w = (scale-exponent*UNIT-fractional_code(h, table)+word) >> shift
                rebuilt = base-exponent*(UNIT >> shift)-bisect_right(cuts, h)
                assert w == rebuilt
                stats['reconstructed'] += 1
    print('table entries, offset, inverse', len(table), offset, dict(stats))


def check_approximation(table, offset):
    """Check both ends of sample mantissa cells and the complete toy Gram."""
    ln2 = arb(2).log()
    gamma = -arb(1).digamma()
    sites = 0
    for j in range(SEGMENTS):
        for t in (0, PIECE//2, PIECE-1):
            h = j*PIECE+t
            estimate = (offset-fractional_code(h, table))*ln2/UNIT
            for endpoint in (h, h+1):
                target = gamma-(1+arb(endpoint)/MANTISSA).log()
                assert abs(estimate-target) < arb('5.1e-7')
                sites += 1
    bits = 7
    scale = bits*UNIT+offset
    level = 1 << bits
    mu, phi = small_weights(level)
    for step in (6, 30, 42, 210):
        coeff = {}
        for d in range(1, level):
            if gcd(d, step) == 1:
                e, h = coordinates(d)
                raw = scale-e*UNIT-fractional_code(h, table)
                coeff[d] = Fraction(mu[d]*raw, scale)
        freq = {b: sum(a/d for d, a in coeff.items() if d % b == 0) for b in coeff}
        norm = sum(phi[b]*v*v for b, v in freq.items())
        direct = sum(a*c/lcm(d, f) for d, a in coeff.items() for f, c in coeff.items())
        G = sum(Fraction(mu[b]**2, phi[b]) for b in coeff)
        residual = sum(phi[b]*(v-mu[b]/(G*phi[b]))**2 for b, v in freq.items())
        assert sum(mu[b]*v for b, v in freq.items()) == 1
        assert direct == norm == 1/G+residual
    print('sample mantissa endpoints, exact Gram checks', sites, 4)


def correlated_rounding(table, offset):
    """Exhaust toy seeds and compare covariance to the common-word formula."""
    bits, shift, step = 6, 3, 6
    level, modulus = 1 << bits, 1 << shift
    mu, _ = small_weights(level)
    scale = bits*UNIT+offset
    active = [d for d in range(1, level) if gcd(d, step) == 1 and mu[d]]
    exponent, h = zip(*(coordinates(d) for d in active))
    raw = np.array([scale-e*UNIT-fractional_code(t, table) for e, t in zip(exponent, h)])
    signs = np.array([mu[d] for d in active])
    seeds = 1 << (bits.bit_length()+shift)
    alpha, beta = np.indices((seeds, seeds)).reshape(2, -1)
    affine = (alpha[:, None]*np.array(exponent)+beta[:, None]) % seeds
    words = affine >> bits.bit_length()
    residues = raw % modulus
    cov = modulus*np.minimum.outer(residues, residues)-np.outer(residues, residues)
    cov *= np.equal.outer(exponent, exponent)
    cov *= np.outer(signs, signs)
    errors = (modulus*((raw+words) >> shift)-raw)*signs
    assert not np.any(errors.sum(axis=0))
    assert np.array_equal(errors.T @ errors, len(errors)*cov)
    wrong = (modulus*((raw+affine % modulus) >> shift)-raw)*signs
    low_failures = np.count_nonzero(wrong.T @ wrong != len(errors)*cov)
    assert low_failures
    n = 13+step*np.arange(256)
    hits = (n[:, None] % active == 0).astype(np.int64)
    measured = np.sum((errors @ hits.T)**2, axis=0)
    expected = np.sum((hits @ cov)*hits, axis=1)
    assert np.array_equal(measured, len(errors)*expected)
    missed = np.count_nonzero(expected != hits @ np.diag(cov))
    assert missed
    # The reciprocal-period comparison includes dyadic boundaries and common divisors.
    pairs = sum(Fraction(1, lcm(d, e)) for d in active for e in active
                if d.bit_length() == e.bit_length())
    larger = sum(Fraction(1, d) for d in range(1, level) if gcd(d, step) == 1)
    assert pairs <= larger+2*larger**2
    print('seed pairs, covariance entries, checked site energies, low-bit errors, '
          'diagonal-only errors', len(errors), cov.size, len(n), low_failures, missed)


def signed_prefixes(table, offset):
    """Recover signed counts via differences of prefix sums in the divisor index."""
    bits, shift = 9, 14
    level = 1 << bits
    scale = bits*UNIT+offset
    mu, _ = small_weights(level)
    rng = Random(709)
    stats = Counter()
    for start in (2053, 3565, 8101):
        slope = 1512
        labels = [start+slope*i for i in range(8)]
        phase = phase_row(3, rng)
        a, b = (rng.randrange(1 << (bits.bit_length()+shift)) for _ in range(2))
        words = [((a*e+b) >> bits.bit_length()) % (1 << shift) for e in range(bits)]
        thresholds = [octave(scale, shift, word, table) for word in words]
        root = (scale+words[0]) >> shift
        scores = []
        for n in labels:
            score = 0
            for d in range(1, level):
                if n % d:
                    continue
                e, h = coordinates(d)
                q = scale-e*UNIT-fractional_code(h, table)
                score += mu[d]*((q+words[e]) >> shift)
            scores.append(score)
            if trial(n):
                assert score == root
                stats['prime scores'] += 1
        for depth in range(4):
            for index in range(1 << depth):
                sites = range(index, len(labels), 1 << depth)
                for axis in (0, 1):
                    prefix = [0]
                    for d in range(1, level):
                        hits = sum(phase[i][axis] for i in sites if labels[i] % d == 0)
                        prefix.append(prefix[-1]+mu[d]*hits)
                    total = 0
                    for e, (base, cuts) in enumerate(thresholds):
                        left, end = 1 << e, (1 << (e+1))-1
                        block = prefix[end]-prefix[left-1]
                        total += (base-e*(UNIT >> shift))*block
                        for h in cuts:
                            first = left+(h*left+MANTISSA-1)//MANTISSA
                            total -= prefix[end]-prefix[first-1]
                            stats['empty suffixes'] += int(first > end)
                    assert total == sum(phase[i][axis]*scores[i] for i in sites)
                    stats['signed components'] += 1
        # Use the original primary and replay only on the selected miniature labels.
        selected = labels[max(range(len(labels)), key=lambda i: abs(scores[i]))]
        assert proof(selected, 3) == trial(selected)
        stats['proof checks'] += 1
    assert stats['prime scores'] and stats['empty suffixes']
    print('prefixes', dict(stats))


def arithmetic(level, offset, shift):
    """Verify the perturbation, conditional variance and execution margins with balls."""
    two = arb(2)
    ln2 = two.log()
    high = arb('.041')
    logz = level*ln2
    cutoff_bits = 530_000
    assert 2**19+2 < cutoff_bits-5000
    assert level-cutoff_bits > cutoff_bits
    assert 20*ln2*(1+20*ln2)+2 < 250
    per_site = high*(logz+251)
    short = high*(cutoff_bits*ln2+251)
    fraction_error = 1/(8*arb(SEGMENTS)**2)+two**-24+ln2/(2*TABLE_SCALE)
    coefficient_error = fraction_error+ln2/UNIT
    assert coefficient_error < arb('5.1e-7')
    assert (ln2/(2*UNIT)+two**-level)/logz < two**-40
    selberg = (1-1/((two**-20).exp()*(1+251/logz))).sqrt()
    harmonic_error = high*((1+251/logz)*arb('.04101')**2+
                           (cutoff_bits*ln2+1)/logz).sqrt()
    table_error = high*(1+251/logz).sqrt()*per_site*coefficient_error
    delta = selberg+harmonic_error+table_error+two**-40
    endpoint = two**(26+24+2*level-START_BITS)
    assert endpoint*(1+2*logz) < two**-122
    deterministic = (1+two**-20)*(1+two**-122)*(1+delta**2)/logz
    scale = level*UNIT+offset
    lower = scale >> shift
    assert 0 < lower < (1 << 34)-1
    pairs = per_site+2*per_site*(arb('.04101')*per_site+short)+1
    variance = high*pairs/(4*lower**2)
    total = (1+1/arb(lower))**2*deterministic+variance
    assert total < energy_bound(level)
    print('level, scale, shift, low scale, relative deterministic, rounded, previous',
          level, scale, shift, lower, float(deterministic*logz),
          float(total*logz), float(energy_bound(level)*logz))
    return total, lower+1


def price(level, shift, energy, scale, draws, blocks, bits):
    width = blocks << bits
    assert width <= 2**26 and draws*width <= 2**28
    high = arb('.041')
    denominator = tilted(high, energy, bits, False)+(width-(1 << bits))*energy
    one = width*high*prime_density(high)/denominator
    net = 1-(1-one)**draws-arb(LOSS.numerator)/LOSS.denominator
    net -= arb(2)**-35+draws*(blocks-1+bits)*arb(2)**-128
    cap = 2*denominator/arb('.04')
    maximum = scale*((1 << bits)*cap).sqrt()
    signed = 1
    while arb(2)**(signed-1) <= maximum:
        signed += 1
    assert signed <= 49 and net > arb('.5')
    mask = 6*bits+bits*(bits-1)//2
    seed = 2*(level.bit_length()+shift)
    random_bits = 2*START_BITS+seed+blocks*mask+128*(1+bits)
    remaining = calendar(draws, width, random_bits)
    calls = draws*(blocks+bits)
    print('draws, blocks, depth, seed bits, signed bits, calls, net, s/call',
          draws, blocks, bits, seed, signed, calls, float(net), float(remaining/calls))


if __name__ == '__main__':
    with ctx.workprec(160):
        constant, lookup_table = lookup()
        check_inverse(lookup_table, constant)
        check_approximation(lookup_table, constant)
        correlated_rounding(lookup_table, constant)
        signed_prefixes(lookup_table, constant)
        long_plan = arithmetic(LEVEL_BITS, constant, 14)
        short_plan = arithmetic(SHORT_LEVEL, constant, 13)
        for count, blocks, bits in ((2, 32, 21), (3, 6, 21), (4, 5, 20)):
            price(LEVEL_BITS, 14, *long_plan, count, blocks, bits)
        price(SHORT_LEVEL, 13, *short_plan, 4, 64, 20)
