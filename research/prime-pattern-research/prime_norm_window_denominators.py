"""Numerical replay of grouped theta denominators, harmonics and complete radii."""

from collections import Counter
from math import ceil, gcd, isqrt, log, pi

import numpy as np
from flint import acb, arb, ctx

from prime_norm_window_heat import count_signed
from prime_norm_window_moments_grid import theta
from prime_norm_window_turns import positive, proof, trial


LENGTH = 16
DAMPING = 32*log(2)
HARMONICS = np.arange(1-LENGTH, LENGTH)
MASKS = np.array([[1, 1, 1], [1, 0, 1], [0, 1, 1]], dtype=float)


def cardinal(start, step):
    labels = start+np.arange(3)*step
    s = DAMPING-2j*pi*HARMONICS
    weights = np.exp(np.outer(labels/(LENGTH*step), s))
    return (MASKS @ weights)*(LENGTH-np.abs(HARMONICS))/LENGTH**2


def balanced(start, step, weights):
    """Multiply by 1-c sin²(pi(t-A)/S), independently setting each integral to zero."""
    phase = np.exp(-2j*pi*(start % step)/step)
    middle = np.pad(weights, ((0, 0), (LENGTH, LENGTH)))
    shifted = np.pad(weights*phase, ((0, 0), (2*LENGTH, 0)))
    sine_square = middle/2-(shifted+np.conj(shifted[:, ::-1]))/4
    frequencies = np.arange(1-2*LENGTH, 2*LENGTH)
    integral = 1/(DAMPING-2j*pi*frequencies)
    multipliers = ((middle @ integral)/(sine_square @ integral)).real
    result = middle-multipliers[:, None]*sine_square
    assert np.max(abs(result @ integral)) < 1e-8
    return frequencies, result


def complete_angles(step):
    """Compute each theta via modular transformations before summing any numerator."""
    table = {}
    for offset in range(step):
        d = step//gcd(step, offset)
        a = offset*d//step
        values = []
        for k in HARMONICS:
            s = acb(32*arb(2).log()/(LENGTH*step),
                    -2*arb.pi()*(arb(a)/d+arb(int(k))/(LENGTH*step)))
            values.append(complex(theta(s)))
        table.setdefault(d, []).append((a, np.array(values)))
    assert sum(map(len, table.values())) == step
    return table


def reduced(table, step, start, weights, sign=-1):
    result = np.zeros(3, dtype=complex)
    for d, rows in table.items():
        group = sum(np.exp(2j*pi*sign*(a*start % d)/d)*values for a, values in rows)
        result += weights @ group/step
    return result


def local_circle(start, modulus):
    squares = np.arange(modulus)**2 % modulus
    points = (squares[:, None]+squares-start) % modulus == 0
    dual = np.fft.fft2(points)
    assert np.max(abs(dual.imag)) < 1e-8
    assert abs(dual[0, 0]-points.sum()) < 1e-9
    return dual.real


def conic_radii(start, step, limit):
    """Share the even and odd circle transforms across all directions and masks."""
    even = step & -step
    odd = step//even
    parts = [(q, pow(step//q, -1, q), local_circle(start, q)) for q in (even, odd)]
    if step <= 72:
        whole = local_circle(start, step)
        product = np.ones_like(whole)
        for q, twist, table in parts:
            index = twist*np.arange(step) % q
            product *= table[np.ix_(index, index)]
        assert np.max(abs(product-whole)) < 1e-8
    radii = np.zeros(limit+1)
    for u in range(isqrt(limit)+1):
        v = np.arange(isqrt(limit-u*u)+1)
        values = np.ones(len(v))
        for q, twist, table in parts:
            values *= table[twist*u % q, twist*v % q]
        radii[u*u+v*v] += values*(1 if u == 0 else 2)*np.where(v == 0, 1, 2)
    return radii


def radial(start, step, frequencies, weights):
    period = LENGTH*step
    rate = DAMPING-2j*pi*frequencies
    decay = pi**2*period/step**2/rate
    gamma = min(decay.real)
    limit = ceil(72/gamma)
    # |C| <= S². At most 8m vectors have squared norm m>0.
    norm = np.max(np.sum(abs(weights), axis=1))
    tail = (pi*period*norm/DAMPING*8*np.exp(-gamma*(limit+1))
            *(limit+1+1/gamma)*(1+1/gamma))
    assert tail < 1e-8
    radii = conic_radii(start, step, limit)
    # Keep even very small coefficients, omitting only exactly zero floating entries.
    indices = np.flatnonzero(radii)
    output = np.zeros((3, len(indices)))
    for j, k in enumerate(frequencies):
        if k < 0:
            continue
        wave = np.exp(-decay[j]*indices)/rate[j]
        output += (1 if k == 0 else 2)*(weights[:, j, None]*wave).real
    output *= pi*period/step**2*radii[indices]
    return output, limit, tail


def histogram(start, step, signed):
    """Independent spatial construction, including all side sites of the narrow kernel."""
    period = step*LENGTH
    slots = start+step*np.arange(3)
    n = np.arange(len(signed))
    difference = n[:, None]-slots
    scaled = np.exp(DAMPING*(slots-n[:, None])/period)
    # Use a reduced argument at removable singularities and near translated samples.
    wrapped = (difference+period//2) % period-period//2
    kernel = (np.sinc(wrapped/step)/np.sinc(wrapped/period))**2
    sampled = (signed[:, None]*scaled*kernel).T
    exact = signed[slots]
    wrapped_total = signed[slots+np.arange(4)[:, None]*period]
    folded = (wrapped_total*2.**(-32*np.arange(4))[:, None]).sum(axis=0)
    at_centers = sampled[:, (n-start) % step == 0].sum(axis=1)
    assert np.max(abs(folded-at_centers)) < 1e-9
    epsilon = 2.**-80
    phase = np.sin(pi*((n-start) % step)/step)
    comb = epsilon**2/(epsilon**2+4*step*(step+epsilon)*phase**2)
    narrow = sampled @ comb
    assert np.max(abs(narrow-folded)) < 1e-9
    assert np.max(abs(folded-exact)) < 1e-6
    assert 9*period*6*2.**(-128)*np.exp(DAMPING*slots[-1]/period) < 1e-19
    return MASKS @ folded, exact


def replay():
    stats = Counter()
    worst = tail_max = 0.
    for step, starts in ((24, (13, 37, 61, 85, 109, 133)),
                         (72, (109, 181, 253)), (1512, (2053, 3565, 8101))):
        signed = np.array(count_signed(4*LENGTH*step-1))
        angles = complete_angles(step) if step < 100 else None
        for start in starts:
            direct, independent = histogram(start, step, signed)
            reference = [positive(start+j*step, 4) for j in range(3)]
            assert np.array_equal(independent, 8*np.array(reference))
            weights = cardinal(start, step)
            if angles:
                value = reduced(angles, step, start, weights)
                worst = max(worst, float(max(abs(value-direct))))
                assert max(abs(value-direct)) < 1e-7
                wrong = reduced(angles, step, start, weights, 1)
                stats['reversed angle'] += int(max(abs(wrong-direct)) > .01)
                stats['denominator groups'] += len(angles)
                stats['reduced totals'] += 3
            variants = [(HARMONICS, weights)]
            if step < 100:
                variants.append(balanced(start, step, weights))
            for frequencies, coefficients in variants:
                groups, limit, tail = radial(start, step, frequencies, coefficients)
                tail_max = max(tail_max, tail)
                value = groups.sum(axis=1)
                error = float(max(abs(value-direct)))
                assert error < 1e-6, (start, step, error)
                worst = max(worst, error)
                stats['radial totals'] += 3
                stats['max index'] = max(limit, stats['max index'])
                if len(frequencies) != len(HARMONICS):
                    assert max(abs(groups[:, 0])) < 1e-6
                    stats['zero-integral totals'] += 3
                else:
                    stats['missing zero'] += int(max(abs(groups[:, 0])) > .01)
                    stats['missing center'] += int(max(independent) > 0)
                    stats['zero-based'] += int(np.any(MASKS[1:] @ independent != independent[1:]))
                    stats['rows'] += 1
                flag, low, high = [round(x/8) % 2 for x in value]
                address = low+2*high
                expected = 0
                for j, hits in enumerate(reference, 1):
                    if hits % 2:
                        expected ^= j
                assert address == expected and flag == sum(reference) % 2
            if step == 1512 and address:
                label = start+(address-1)*step
                verdict = proof(label, 3)
                assert verdict == trial(label)
                stats['proof pass' if verdict else 'proof reject'] += 1
            stats['empty'] += int(address == 0)
            stats['zero sites'] += reference.count(0)
            stats['composite marks'] += sum(x > 1 for x in reference)
    print('grouped rows', dict(stats))
    print('worst numerical error', worst, 'largest analytic tail', tail_max)
    assert stats['proof pass'] and stats['proof reject'] and stats['empty']


def scaling():
    """Give the summation oracle the most helpful complete terms in any order."""
    print('step | flag | constant | absolute sum | max other | necessary terms')
    for step in (24, 72, 216, 648, 1944):
        start = 4*step+13
        weights = cardinal(start, step)
        groups, _, tail = radial(start, step, HARMONICS, weights)
        flag = groups[0]
        exact = 8*sum(positive(start+j*step, 4) for j in range(3))
        assert abs(flag.sum()-exact) < .001
        # Even allowing all helpful signs first, omitted tails can supply at most 'tail'.
        needed = flag[0]-exact-.25-tail
        useful = np.sort(-flag[1:][flag[1:] < 0])[::-1]
        assert needed > 0 and useful.sum() >= needed
        count = 1+int(np.searchsorted(useful.cumsum(), needed))
        print(step, exact, round(flag[0], 5), round(abs(flag).sum(), 5),
              round(max(abs(flag[1:])), 5), count)


if __name__ == '__main__':
    with ctx.workprec(140):
        replay()
    scaling()
