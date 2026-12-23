"""Common-denominator and rational digit filters for the complete theta rows."""

from collections import Counter
from math import comb, isqrt
from random import Random

import numpy as np
from flint import acb, arb, ctx

from prime_norm_window_heat import count_signed
from prime_norm_window_turns import H, WIDTHS, positive, proof, trial


def subset_sums(ratio, degree):
    """Flag and all one-based address geometric sums, including ratio one."""
    values = [ratio]
    for _ in range(1, degree):
        values.append(values[-1]**2)
    prefix = [acb(1)]
    for value in values:
        prefix.append(prefix[-1]*(1+value))
    suffix = acb(1)
    bits = []
    for index in reversed(range(degree)):
        bits.append(prefix[index]*values[index]*suffix/ratio)
        suffix *= 1+values[index]
    return [(prefix[-1]-1)/ratio, *reversed(bits)]


def cleared_poles():
    stats = Counter()
    for degree in (1, 2, 3, 4, 5):
        length = 4 << degree
        root = (acb(2)/length).exp_pi_i()
        rate = (arb(12)/length).exp()
        moments = [subset_sums(rate*root**k, degree) for k in range(length)]
        for offset in (-3, 0, 1, 4, length-1):
            z = (1-arb(2)**-60)*root**(-offset)
            denominator = 1-z**length
            for col in range(degree+1):
                result = sum(row[col]*z**k for k, row in enumerate(moments))/denominator
                direct = sum(rate**j/(1-z*root**j) for j in range(2**degree-1)
                             if not col or ((j+1) >> (col-1)) & 1)
                assert abs(result-direct) < arb(2)**-90
                stats["mask fractions"] += 1
                stats["missing denominator"] += int(abs(result*denominator-direct) > .1)
    print("cleared poles", dict(stats))


def block_sums(ratio, degree, left, log_width):
    """Masks for a dyadically aligned block of one-based integers, excluding zero."""
    n = 1 << log_width
    scale = ratio**(left-1)
    lower = subset_sums(ratio, log_width)
    all_indices = scale*(1+ratio*lower[0])
    flag = all_indices if left else all_indices-scale
    low_bits = [scale*ratio*v for v in lower[1:]]
    high_bits = [all_indices if (left >> k) & 1 else acb(0)
                 for k in range(log_width, degree)]
    return [flag, *low_bits, *high_bits]


def block_poles(degree, rate, z, order, stats):
    """Far blocks use shared moments. The near leaves are evaluated individually."""
    length = 4 << degree
    root = (acb(2)/length).exp_pi_i()
    result = [acb(0) for _ in range(degree+1)]
    error = arb(0)
    stack = [(0, degree)]
    while stack:
        left, log_width = stack.pop()
        width = 1 << log_width
        center = arb(2*left+width-1)/2
        phase = z*(acb(2*(center-1))/length).exp_pi_i()
        denom = 1-phase
        if log_width == 0:
            if left:
                value = rate**(left-1)/denom
                for bit in range(degree+1):
                    if not bit or (left >> (bit-1)) & 1:
                        result[bit] += value
                stats["leaves"] += 1
            continue
        radius = abs(z)*arb.pi()*(width-1)/(length*abs(denom))
        if not radius < arb(1)/4:
            stack.extend([(left, log_width-1), (left+width//2, log_width-1)])
            continue
        stats["blocks"] += 1
        stats["grouped slots"] += width-int(left == 0)
        error += width*rate**(left+width)*radius**order/((1-radius)*abs(denom))
        moments = []
        for j in range(order):
            factor = (acb(2*j*(1-center))/length).exp_pi_i()
            row = block_sums(rate*root**j, degree, left, log_width)
            moments.append([factor*value for value in row])
        for k in range(order):
            multiplier = (phase/denom)**k/denom
            for bit in range(degree+1):
                diff = sum((-1)**(k-j)*comb(k, j)*moments[j][bit] for j in range(k+1))
                result[bit] += multiplier*diff
    return result, error


def block_controls():
    stats = Counter()
    worst = 0.
    for degree in (5, 7, 9):
        length = 4 << degree
        rate = (arb(12)/length).exp()
        root = (acb(2)/length).exp_pi_i()
        for offset in (0, length//8+arb(".125"), -length//3):
            z = (1-arb(2)**-40)*acb(-2*arb(offset)/length).exp_pi_i()
            reference = [acb(0) for _ in range(degree+1)]
            for j in range(2**degree-1):
                term = rate**j/(1-z*root**j)
                for bit in range(degree+1):
                    if not bit or ((j+1) >> (bit-1)) & 1:
                        reference[bit] += term
            values, error = block_poles(degree, rate, z, 40, stats)
            assert error < arb(2)**-55
            for value, expected in zip(values, reference):
                assert abs(value-expected) < error+arb(2)**-100
                worst = max(worst, float(abs(value-expected).upper()))
                stats["masks"] += 1
    print("block approximation", dict(stats), "peak discrepancy", worst)


def gate_balls(t, degree):
    """Independent interval reference at a fractional slot index, t=(n-A)/S."""
    yes, no = [], []
    for k in range(degree+2):
        x = ((t+arb("1.5"))/2**k).sin_pi()
        a = (1-x)**(2**(k+8))
        b = (1+x)**(2**(k+8))
        yes.append(a/(a+b))
        no.append(b/(a+b))
    high_zero = no[-1]*no[-2]
    low_zero = arb(1)
    for v in no[:-2]:
        low_zero *= v
    return [high_zero*(1-low_zero), *(high_zero*y for y in yes[:-2])]


def all_masks():
    stats = Counter()
    rng = Random(317)
    for width in WIDTHS:
        degree = width.bit_length()
        length = 4 << degree
        stats["distinct masks"] += degree+1
        indices = {-1, 0, 1, width-1, width, width+1, length-2, length-1}
        for k in range(degree):
            indices.update((2**k-2, 2**k-1, width-2**k))
        indices.update(rng.randrange(-length, 2*length) for _ in range(30))
        for j in sorted(indices):
            address = (j+1) % length
            valid = 1 <= address <= width
            expected = [valid, *(valid and bool(address & (1 << k)) for k in range(degree))]
            for fraction in (-.25, 0., .25):
                values = gate_balls(arb(j)+fraction, degree)
                for a, b in zip(values, expected):
                    assert abs(a-int(b)) < arb(2)**-340
                    stats["bit decisions"] += 1
                stats["sites"] += 1
    assert stats["distinct masks"] == 67
    print("production address dimensions", dict(stats))


def rational_rows(offsets, step, log_length, damping, epsilon):
    """Build all unit masks for one row width without scanning its positions."""
    degree = log_length-2
    period = step << log_length
    t = offsets/step
    yes, no = [], []
    scale = np.full_like(t, np.exp(-damping*step/period))
    for k in range(log_length):
        phase = ((t+1.5) % (2**(k+1)))/2**k
        x = np.sin(np.pi*phase)
        ratio = (1-np.abs(x))/(1+np.abs(x))
        # Squaring keeps the two complementary weights accurate near either end.
        for _ in range(k+8):
            ratio *= ratio
        small = ratio/(1+ratio)
        large = 1/(1+ratio)
        yes.append(np.where(x > 0, small, large))
        no.append(np.where(x > 0, large, small))
        if k < degree:
            scale *= no[-1]+yes[-1]*np.exp(damping*2**k/2**log_length)
    any_bit = np.zeros_like(t)
    for k in range(degree):
        any_bit = yes[k]+no[k]*any_bit
    gate = no[-1]*no[-2]
    sin = np.sin(np.pi*((offsets+step//2) % step-step//2)/step)
    comb = epsilon**2/(epsilon**2+4*step*(step+epsilon)*sin**2)
    total = comb*scale*gate
    return np.array([total*any_bit, *(total*bit for bit in yes[:-2])])


def selections(start, unit, size, depth):
    """Feed all lattice coefficients, without imposing any gaps, to the row reader."""
    stats = Counter()
    period = unit*32
    histogram = np.asarray(count_signed(period-1), dtype=np.float64)
    indices = np.arange(period)
    damping = 128*np.log(2)
    epsilon = 2.**-80
    weighted = histogram*np.exp(-damping*indices/period)
    answers = [positive(start+i*unit, 4) for i in range(size)]
    cases = {}
    worst = 0.
    for degree in (1, 2, 3):
        step = period//(4 << degree)
        stride = step//unit
        width = 2**degree-1
        raw = rational_rows(indices, step, degree+2, damping, epsilon)
        cases[degree] = []
        for first in range(size-(width-1)*stride):
            origin = start+first*unit
            values = (np.roll(raw, origin, axis=1) @ weighted)*np.exp(damping*origin/period)
            marks = answers[first:first+width*stride:stride]
            expected = [sum(marks)]
            for k in range(degree):
                expected.append(sum(x for j, x in enumerate(marks, 1) if (j >> k) & 1))
            residual = np.max(np.abs(values-8*np.array(expected)))
            worst = max(worst, float(residual))
            assert residual < 1e-7
            flag, *bits = [round(v/8) % 2 for v in values]
            address = sum(b << k for k, b in enumerate(bits))
            direct = 0
            for j, value in enumerate(marks, 1):
                if value % 2:
                    direct ^= j
            assert address == direct
            cases[degree].append((flag, None if address == 0 else first+(address-1)*stride))
            stats["rows"] += 1
            stats["mask totals"] += len(expected)
    verdicts = {}
    for a in cases[3]:
        for b in cases[2]:
            for c in cases[1]:
                chosen = a if a[0] else b if b[0] else c
                index = chosen[1]
                if index is None:
                    stats["empty"] += 1
                    continue
                n = start+unit*index
                if n not in verdicts:
                    verdicts[n] = proof(n, depth)
                    assert verdicts[n] == trial(n)
                stats["pass" if verdicts[n] else "reject"] += 1
    stats["distinct proof checks"] = len(verdicts)
    print("unmodified histogram", len(histogram), dict(stats), "peak error", worst)


def support():
    """Check nearby represented points in a fixed class by two integer roots."""
    stats = Counter()
    for modulus in (1, 8, 29, 56, 211):
        for point in (2**48+3, 2**72+9, 2**96-39):
            root = isqrt(point)
            for u in range(0, modulus, max(1, modulus//7)):
                for v in range(0, modulus, max(1, modulus//7)):
                    x = root-(root-u) % modulus
                    other = isqrt(point-x*x)
                    y = other-(other-v) % modulus
                    norm = x*x+y*y
                    assert norm % modulus == (u*u+v*v) % modulus
                    assert abs(point-norm) <= 8*modulus**2*isqrt(root)
                    stats["mesh"] += 1
    # The direction count below uses grid length P>2^(H-28).
    assert (H-28)//2-100-8-83_047_500 > H//4+60+240
    assert 4*4_210_802 < 2**25
    print("support", dict(stats))


if __name__ == "__main__":
    with ctx.workprec(320):
        cleared_poles()
    with ctx.workprec(480):
        all_masks()
    with ctx.workprec(720):
        block_controls()
    selections(541, 1512, 13, 3)
    selections(3565, 4536, 21, 4)
    support()
