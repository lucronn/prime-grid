"""Shift bounds and a finite square-tail certificate at the original line width."""

from collections import Counter
from fractions import Fraction as Q
from math import floor, gcd, prod
from time import process_time

import numpy as np
from flint import ctx

from quadratic_line_cubes import INDEX_BITS, U, W
from quadratic_line_fourth import even_lines, factor
from quadratic_line_square_tail import MAX_G_BITS, SPLIT_COUNT, X_BITS, false_budget
from structure import primes_through


def v2(n):
    assert n
    return (n & -n).bit_length()-1


def difference(x, shift, modulus):
    h = v2(shift)
    odd = shift >> h
    den = x*(x+shift)
    value = -odd*(x+shift//2)*pow(den, -2, modulus)
    derivative = odd*(3*den+shift*shift)*pow(den, -3, modulus)
    return value % modulus, derivative % modulus


def stationary_checks():
    stats = Counter()
    for exponent in range(2, 11):
        modulus = 2**exponent
        half = 2**(exponent//2)
        stride = modulus//half
        for shift in (8, 16, 24, 40, 48):
            original = modulus*2**(v2(shift)+1)
            values = [difference(x, shift, modulus) for x in range(1, modulus, 2)]
            at_half = Counter(d % half for _, d in values[:half//2])
            assert max(at_half.values()) <= 8
            full = Counter(d for _, d in values)
            assert max(full.values()) <= 8
            stats["eight roots"] += max(full.values()) == 8
            for i, (value, derivative) in enumerate(values):
                x = 2*i+1
                raw = (pow(x+shift, -2, original)-pow(x, -2, original)) % original
                assert raw == value*2**(v2(shift)+1)
                assert derivative % 2
                assert difference(x+stride, shift, modulus)[0] == (value+stride*derivative) % modulus
                for step in (4, 8, 16):
                    delta = (difference(x+step, shift, 2**16)[1]-difference(x, shift, 2**16)[1]) % 2**16
                    assert v2(delta) == v2(step)+2
                    stats["derivatives"] += 1
                stats["linearizations"] += 1
            for multiplier in (1, 5):
                phases = np.zeros(modulus, dtype=complex)
                phases[1::2] = np.exp(2j*np.pi*multiplier*np.array([v for v, _ in values])/modulus)
                twists = np.fft.ifft(phases)*modulus
                assert abs(twists[0]) < 1e-7
                for frequency, total in enumerate(twists):
                    limit = stride*at_half[-frequency*pow(multiplier, -1, half) % half]
                    assert abs(total) <= limit+1e-7
                    stats["twists"] += 1
                    stats["vanish"] += not limit
        for x in range(1, modulus, 2):
            # The derivative valuation argument requires a sufficiently divisible shift.
            a = difference(x, 2, 2**16)[1]
            b = difference(x+4, 2, 2**16)[1]
            stats["short shift failures"] += (a-b) % 32 != 16
        # A zero difference has no cancellation at zero frequency.
        units = range(1, modulus, 2)
        zero = sum(np.exp(2j*np.pi*(pow(x, -2, modulus)-pow(x, -2, modulus))/modulus)
                   for x in units)
        assert zero == modulus//2
        stats["equal shift failures"] += abs(zero) > 1e-7
    assert stats["eight roots"] and stats["short shift failures"]
    print("Stationary-phase controls", dict(stats))


def translated_checks():
    stats = Counter()
    for wheel in (1, 3, 5):
        for auxiliary in (1, 7):
            for bits in (5, 8, 11):
                power = 2**bits
                modulus = power*wheel**2
                stride = 8*wheel**2
                dyadic = pow(wheel**2, -1, power)
                odd = pow(power, -1, wheel**2)
                for length in (13, 2*power+19):
                    for frequency in (1, 2, 3, power):
                        for start in (1, 5):
                            count = 4
                            ranks = range(-(count-1)*stride, length)
                            fixed = np.zeros(len(ranks), dtype=complex)
                            terms = np.zeros(length, dtype=complex)
                            direct = 0j
                            for j, n in enumerate(ranks):
                                x = start+2*auxiliary*n
                                if gcd(x, wheel) == 1:
                                    angle = frequency*odd*pow(x, -2, wheel**2) % (wheel**2)
                                    fixed[j] = np.exp(2j*np.pi*angle/wheel**2)
                                    if n >= 0:
                                        raw = frequency*pow(x, -2, modulus) % modulus
                                        direct += np.exp(2j*np.pi*raw/modulus)
                                if n >= 0:
                                    angle = frequency*dyadic*pow(x, -2, power) % power
                                    terms[n] = np.exp(2j*np.pi*angle/power)
                            shifted = np.zeros((count, len(ranks)), dtype=complex)
                            for j in range(count):
                                offset = (count-1-j)*stride
                                shifted[j, offset:offset+length] = terms
                            repeated = shifted.sum(axis=0)
                            value = fixed @ repeated/count
                            assert abs(value-direct) < 1e-7
                            energy = np.vdot(repeated, repeated).real
                            bound = len(ranks)*energy/count**2
                            assert abs(value)**2 <= bound+1e-7
                            correlations = 0
                            for gap in range(1, count):
                                step = stride*gap
                                inner = np.vdot(terms[:max(0, length-step)], terms[step:])
                                correlations += (count-gap)*inner.real
                            assert abs(energy-(count*length+2*correlations)) < 1e-7
                            stats["windows"] += 1
                            stats["nonunits"] += np.count_nonzero(fixed == 0)
                            stats["wrapping"] += length > power
                            stats["wrong without odd part"] += abs(terms.sum()-direct) > 1e-7
    assert stats["wrong without odd part"]
    print("Translated sums", dict(stats))


def box_checks():
    stats = Counter()
    for a, z, first, period in even_lines():
        for i in range(period):
            t = first+18*i
            g = gcd(a, t)
            ag, tg = a//g, t//g
            n = ag*ag-2*(z*tg)**2
            values = factor(n)
            volume = sum((first+18*j) % g == 0 for j in range(period))
            assert tg < 36*volume
            # Use the actual enclosing numerator on tiny lines where V can round to one.
            delta = 2*(z*((first+18*(period-1))//g))**2
            square_part = prod(p**(e//2) for p, e in values)
            for m in range(1, square_part+1):
                if square_part % m:
                    continue
                r = n//(m*m)
                assert gcd(m, z) == 1
                assert (r-ag*ag*pow(m, -2, z*z)) % (z*z) == 0
                base = 1 << (m.bit_length()-1)
                for cuts in (1, 2, 8, 512, 8192):
                    piece = (m-base)*cuts//base
                    left = base+Q(base*piece, cuts)
                    right = left+Q(base, cuts)
                    assert left <= m < right
                    low, high = (ag*ag-delta)/(right**2), ag*ag/left**2
                    assert low < r <= high
                    assert floor(low)+1 <= r <= floor(high)
                    assert high-low <= (delta+Q(2*ag*ag, cuts))/base**2
                    stats["pieces"] += 1
                    stats["nontrivial"] += m > 1
                    if r < ag*ag/(right**2):
                        stats["missed without delta"] += 1
                        assert cuts > 8
    assert stats["nontrivial"] and stats["missed without delta"]
    print("Narrow graph boxes", dict(stats))


def certificate():
    # All large quantities below are binary exponents, without constructing the operands.
    wheel_floor = 24_199_213
    z_floor = U+wheel_floor
    z_ceil = z_floor+1
    v_floor = INDEX_BITS-MAX_G_BITS-1
    ratio = X_BITS-z_floor-INDEX_BITS+1
    assert ratio == 460_389
    coarse = 2*(X_BITS-z_ceil-INDEX_BITS-1)+299
    assert coarse-311 > 900_000
    q = prod([p for p in primes_through(25_000) if p >= 11 and p % 8 in (3, 5)][:1024])
    qbits = q.bit_length()
    assert qbits < 15_360 and Q(3, 5)**1024 < Q(1, 2**754)
    cuts = 1_000_000
    switch = 9_000_000
    drop = 4_000_000
    m_ceil = INDEX_BITS+switch
    assert 2*ratio+1 < cuts and m_ceil < 2*z_floor
    assert 2*z_floor-2*switch+11 > 120_000_000
    assert 2*19**2+1 < 2**11
    assert cuts+qbits+611 < v_floor and cuts+2*qbits < v_floor
    main = 311+1-754+28
    assert main < -410
    # Uniform Cauchy bound after dropping the L²-periodic odd weight.
    translates = 30_000_000
    high = 80_000_000
    assert 3+2*(wheel_floor+1)+translates < v_floor-300
    assert 2*U-high-translates-5 > 6_000_000
    assert 1+2*z_ceil*Q(7, 10) < 2**27
    corr = U+3+27
    assert corr < m_ceil-translates
    phase_ceil = (2*m_ceil-translates+3)//2
    assert m_ceil+27-high < phase_ceil
    total = phase_ceil+28+2*qbits+cuts+28
    assert total < v_floor-4_000_000
    print("V lower, ratio, Q bits, small-box main relative exponent", v_floor, ratio, qbits, main)
    print("Coarse first-box area / V exceeds 2^", coarse)
    print("Dyadic correlation, Cauchy sum, aggregate error exponents", corr, phase_ceil, total)
    # Restore the coarse full graph estimate using the smaller power of two.
    lowered = z_ceil-drop
    assert m_ceil < 2*(lowered-1)
    mixed_main = 2*ratio+2*drop-switch
    assert mixed_main+28 < -70_000
    assert 2*(ratio+drop-switch) < 0
    mixed_error = 1+lowered+3*SPLIT_COUNT+26+55+28
    assert mixed_error < v_floor-2_000_000
    rest = 3*(X_BITS-2*(lowered-1))+SPLIT_COUNT+3
    assert rest < v_floor-400
    print("Intermediate main, error, final direct pair exponents", mixed_main, mixed_error, rest)
    assert 2*z_ceil < 2**28
    assert (1+X_BITS*Q(7, 10))/2**300 < Q(1, 2**272)
    false_budget(v_floor)
    print("T4 square budget unchanged at u, slots per unit", U, W)


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    stationary_checks()
    translated_checks()
    box_checks()
    certificate()
    print("CPU excluding imports", process_time()-start_time)

