"""Finite quadratic chirps, with separate node and full-tree moment checks."""

from collections import Counter

import numpy as np
from flint import acb, arb, ctx

from prime_norm_window_sampler_panels import progression, scores
from prime_norm_window_turns import proof, trial


def leaf_order(width, parity):
    if not parity:
        return np.arange(width)
    bits = width.bit_length()-1
    return np.array([int(format(i, f'0{bits}b')[::-1], 2) for i in range(width)])


def measure(values, u_bits, v_bits, stats, parity=True):
    """Sum over every grid point. Column order makes siblings adjacent."""
    width = len(values)
    bits = width.bit_length()-1
    order = leaf_order(width, parity)
    data = np.array(values, dtype=float)[order]
    energy = data**2
    scale = max(1, sum(energy))
    grid = 2**max(u_bits, v_bits)
    seeds = 2**(u_bits+v_bits)
    roots = np.exp((2j*np.pi/grid)*np.arange(grid))
    roots[grid//4] = 1j
    roots[grid//2:] = -roots[:grid//2]
    moments = np.zeros((bits, 3, width))
    for start in range(0, seeds, 2048):
        rows = np.arange(start, min(seeds, start+2048))[:, None]
        u = (rows >> v_bits)*(grid >> u_bits)
        v = (rows % 2**v_bits)*(grid >> v_bits)
        exponents = (u*order+v*order**2) % grid
        sums = roots[exponents]*data
        law = np.ones(sums.shape)
        for level in range(bits):
            span = 2**level
            child = np.abs(sums)**2
            child[child < 1e-25*scale] = 0
            left, right = child[:, ::2], child[:, 1::2]
            total = left+right
            stats['zero sums'] += int(np.count_nonzero(total == 0))
            tied = (total > 0) & (abs(left-right) < 1e-13*scale)
            stats['positive ties'] += int(np.count_nonzero(tied))
            # Before the split, law contains h_i within the child's own subtree.
            product = np.repeat(left*right, 2*span, axis=1)
            moments[level, 2] += (product*law).sum(axis=0)
            share = np.zeros_like(child)
            np.divide(child, np.repeat(total, 2, axis=1), out=share,
                      where=np.repeat(total > 0, 2, axis=1))
            law *= np.repeat(share, span, axis=1)
            sums = sums[:, ::2]+sums[:, 1::2]
            mass = np.repeat(np.abs(sums)**2, 2*span, axis=1)
            moments[level, 0] += (mass*law).sum(axis=0)
            moments[level, 1] += (mass*mass*law).sum(axis=0)
    moments /= seeds
    errors = []
    for level, (first, second, mixed) in enumerate(moments):
        span = 2**level
        parent = np.repeat(energy.reshape(-1, 2*span).sum(axis=1), 2*span)
        children = energy.reshape(-1, 2, span).sum(axis=2)
        sibling = np.repeat(children[:, ::-1].ravel(), span)
        errors.append((max(abs(first-energy))/scale,
                       max(0, max(second-energy*(3*parent-2*energy)))/scale**2,
                       max(abs(mixed-energy*sibling))/scale**2))
    stats['grids'] += 1
    stats['phase vectors'] += seeds
    stats['node leaf checks'] += bits*width
    return np.array(errors)


def interval_check(values, precision):
    """Top-down direct interval sums, with exact zeros in a cyclotomic basis."""
    width = len(values)
    grid = 2**precision
    roots = [acb(2*arb(i)/grid).exp_pi_i() for i in range(grid//2)]
    first = [arb(0) for _ in values]
    second = [arb(0) for _ in values]
    mixed = [arb(0) for _ in values]
    zeros = 0
    for u in range(grid):
        for v in range(grid):
            exponents = [(i*u+i*i*v) % grid for i in range(width)]

            def power(indices):
                nonlocal zeros
                # The only relation needed is zeta^(grid/2) = -1.
                coeff = Counter()
                for i in indices:
                    sign, index = divmod(exponents[i], grid//2)
                    coeff[index] += -values[i] if sign else values[i]
                if not any(coeff.values()):
                    zeros += 1
                    return arb(0)
                total = sum((c*roots[index] for index, c in coeff.items()), acb(0))
                mass = total.real*total.real+total.imag*total.imag
                assert mass > 0, (coeff, total, mass)
                return mass

            def walk(indices):
                if len(indices) == 1:
                    return {indices[0]: arb(1)}
                left, right = indices[::2], indices[1::2]
                x, y = power(left), power(right)
                if x+y == 0:
                    return {}
                result = {}
                for section, amount in ((left, x), (right, y)):
                    if amount == 0:
                        continue
                    for i, h in walk(section).items():
                        if len(indices) == width:
                            mixed[i] += x*y*h
                        result[i] = h*amount/(x+y)
                return result

            sites = list(range(width))
            b = power(sites)
            for i, h in walk(sites).items():
                first[i] += b*h
                second[i] += b*b*h
    tolerance = arb(2)**-90
    energy = sum(a*a for a in values)
    for i, a in enumerate(values):
        sibling = sum(b*b for b in values[1-i%2::2])
        assert abs(first[i]/grid**2-a*a) < tolerance
        assert abs(mixed[i]/grid**2-a*a*sibling) < tolerance
        assert second[i]/grid**2 < a*a*(3*energy-2*a*a)+tolerance
    print('interval phases, leaves, exact zeros', grid**2, width, zeros)


def miniature():
    step, labels = progression(5, 1, 128)
    _, peak, values = scores(step, labels[:8], 13)
    for n, a in zip(labels, values):
        prime = trial(n)
        assert proof(n, 5) == prime and (not prime or a == peak)
    return values


def run():
    stats = Counter()
    real = miniature()
    maximum = np.zeros(3)
    for bits in (2, 3, 4):
        width = 2**bits
        arrays = [(1,)*width, tuple((i*i+3*i+4) % 9-4 for i in range(width)),
                  (0, 1, 0, 1)*(width//4)]
        if bits == 3:
            arrays.extend((real, (2, -1, 1, -2, 2, 1, -3, 0), (0,)*8))
        for data in arrays:
            errors = measure(data, 2*bits, 2*bits, stats)
            maximum = np.maximum(maximum, errors.max(axis=0))
    assert max(maximum) < 1e-11
    print('full grids', dict(stats), 'worst scaled first, excess, sibling', maximum)
    interval_check((2, -1, 1, -2, 2, 1, -3, 0), 6)

    controls = Counter()
    # In the odd subtree, the pairs (1,5), (3,7) alias at u=3 bits, v=6.
    alias = measure((0, 1)*4, 3, 6, controls)
    assert abs(alias[1, 2]*16-1) < 1e-12
    # With full linear precision, square gaps 16 and 32 still alias modulo 16.
    quadratic_alias = measure((1, 0)*4, 6, 4, controls)
    assert abs(quadratic_alias[1, 2]*16-1) < 1e-12
    # At spacing four these two grids only produce real relative signs.
    spike = (2, 0, 0, 0, 1, 0, 0, 0)
    short = measure(spike, 3, 5, controls)
    assert abs(short[0, 1]*25-4.8) < 1e-12
    geometric = measure((1,)*8, 6, 0, controls)
    wrong = measure((2, -1, 1, -2, 2, 1, -3, 0), 6, 6, controls, parity=False)
    print('low-u and low-v sibling, spike excess, geometric, high-first',
          alias[1, 2]*16, quadratic_alias[1, 2]*16, short[0, 1]*25,
          geometric.max(axis=0), wrong.max(axis=0))
    assert geometric[:, 1:].max(axis=0).min() > 1e-4
    assert wrong[:, 0].max() > 1e-4 and wrong[:, 2].max() > 1e-5
    print('controls', dict(controls))


if __name__ == '__main__':
    with ctx.workprec(160):
        run()
