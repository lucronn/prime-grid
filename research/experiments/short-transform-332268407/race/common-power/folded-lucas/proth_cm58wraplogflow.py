"""Approximate fractional Dirichlet powers by Fourier transforms on the finite unit group."""

from math import prod
from statistics import median
from time import process_time

import numpy as np
from flint import acb, arb, ctx, fmpz

from proth_cm58wrapkernel import M, proth
from proth_cm58wraplogband import CASES, ELL, SURVIVORS, ranks, survivors
from proth_cm58wraplogheat import LONG_TIMES, LONG_WEIGHTS, TIMES, WEIGHTS
from proth_cm58wraplogtrace import unit_grid

COUNT_FILTER = (51, 220)
RANK_FILTER = (84, 594)


def ball(x):
    return arb(x.numerator) / x.denominator


def bounds():
    rho = arb(5)/4
    alpha = rho.zeta()*(1 - 2**(-rho))*(1 - 3**(-rho))
    tail = arb(384-6)**(1-rho) / (3*(rho-1))
    envelope = rho.zeta()*(1 + alpha/(1-alpha*tail))
    assert alpha*tail < 1 and envelope < 32
    assert arb.pi()**2/9 - 1 < arb("0.1")
    print("Tail contraction and projected envelope", float(alpha*tail), float(envelope))
    for (length, degree), bits, max_weight in ((COUNT_FILTER, 31, 1),
                                              (RANK_FILTER, 56, ELL-1)):
        stop = 4*(-2*arb.pi()*degree/length).exp()
        error = 32*(stop + arb(2)**(-3*(length-1)/arb(4)))
        assert error < arb(2)**(-bits)
        mass = SURVIVORS*max_weight
        assert 2*mass*32 < 1 << bits
        print("Shifts, individual and pooled alias bounds, internal absolute error bits",
              degree+1, float(error), float(mass*error), 2*(M+30)+bits+3)


def nodes(period, degree):
    """Recover all cosine weights from the squared Chebyshev polynomial."""
    length = 2*degree+1
    rho = 1/(arb.pi()/period).cos()
    denominator = rho.chebyshev_t(degree)
    samples = [(((arb(k)/length).cos_pi()*rho).chebyshev_t(degree)/denominator)**2
               for k in range(length)]
    coefficients = acb.dft(samples, inverse=True)
    weights = [value.real*(1+(k > 0)) for k, value in enumerate(coefficients[:degree+1])]
    assert all(w > 0 for w in weights) and sum(weights).contains(1)
    return weights


def flow(m, width, labels, weights):
    """All seven heat levels from one transform per shift and one inverse per level."""
    grid = unit_grid(width << m)
    indices = np.flatnonzero(np.isin(grid[1, 0], labels))
    values = grid[1, 0, indices]
    assert len(values) == len(labels)
    total = np.zeros((len(TIMES), len(labels)))
    unfiltered = np.zeros_like(total)
    initial = 1.0/grid.astype(float)**2
    initial[0, 0, 0] = 0
    phase = -2j*np.pi*np.log2(grid)/COUNT_FILTER[0]
    step = np.exp(phase)
    shifted = initial.astype(complex)
    for k, weight in enumerate(weights):
        response = np.fft.fftn(shifted)
        scale = np.exp(-k*phase[1, 0, indices])/initial[1, 0, indices]
        for i, t in enumerate(TIMES):
            response = 2*response / (np.sqrt(1 + 2*float(t)*response) + 1)
            channel = (response[0].sum(0) - response[1].sum(0))/4
            line = (np.fft.ifft(channel)[indices]*scale).real
            if k == 0:
                unfiltered[i] = line
            total[i] += weight*line
        shifted *= step
    return list(map(int, values)), total, unfiltered


def ball_flow(m, width, labels):
    """Independent interval implementation for the ten weighted heat levels."""
    period, degree = RANK_FILTER
    grid = unit_grid(width << m)
    size = grid.shape[-1]
    axis = [int(n) for n in grid.ravel()]
    indices = [axis.index(n) for n in labels]
    assert all(2*size <= i < 3*size for i in indices)
    phases = [-2*arb(n).log()/(arb(2).log()*period) for n in axis]
    total = [[arb(0) for _ in labels] for _ in LONG_TIMES]
    for k, w in enumerate(nodes(period, degree)):
        initial = [acb(k*s).exp_pi_i()/(n*n) if n > 1 else acb(0)
                   for n, s in zip(axis, phases)]
        a, b, c, d = [acb.dft(initial[i:i+size]) for i in range(0, len(initial), size)]
        rows = [[x+y+z+t for x, y, z, t in zip(a, b, c, d)],
                [x-y+z-t for x, y, z, t in zip(a, b, c, d)],
                [x+y-z-t for x, y, z, t in zip(a, b, c, d)],
                [x-y-z+t for x, y, z, t in zip(a, b, c, d)]]
        for r in range(len(LONG_TIMES)):
            rows = [[(1+v).sqrt()-1 for v in row] for row in rows]
            channel = [x+y-z-u for x, y, z, u in zip(*rows)]
            response = acb.dft(channel, inverse=True)
            for j, i in enumerate(indices):
                # Undo the input weight and divide by the four sign channels and time.
                total[r][j] += w*(response[i-2*size]/initial[i]).real*(1 << r)/2
    return total


def reference(n, t):
    """Use supplied factors only for independent checks after the transform."""
    return prod((t+j)/(j+1) for _, e in fmpz(n).factor() for j in range(e))/t


def count_trials():
    groups = [(m, w, list(survivors(m, w).values())) for m, w in CASES[:3]]
    start = process_time()
    weights = list(map(float, nodes(*COUNT_FILTER)))
    results = [flow(m, w, labels, weights) for m, w, labels in groups]
    elapsed = process_time()-start
    direct_times = []
    for _ in range(31):
        start = process_time()
        flags = [[proth(n) for n in ns] for ns, _, _ in results]
        direct_times.append(process_time()-start)
    interpolation = np.array(list(map(float, WEIGHTS)))
    for (m, _, _), (ns, filtered, plain), truth in zip(groups, results, flags):
        exact = np.array([[float(reference(n, t)) for n in ns] for t in TIMES])
        assert all(bool(fmpz(n).is_prime()) == y for n, y in zip(ns, truth))
        assert np.max(abs(filtered-exact)) < 2**-31
        assert np.all(np.rint(interpolation@filtered) == truth)
        raw = interpolation@plain.sum(1)
        result = interpolation@filtered.sum(1)
        assert round(result) == sum(truth) and round(raw) != sum(truth)
        print("m, labels, raw and filtered counts, largest raw and filtered errors",
              m, len(ns), raw, result, np.max(abs(plain-exact)), np.max(abs(filtered-exact)))
    print("CPU ms filtered transform and Proth", 1000*elapsed, 1000*median(direct_times))


def rank_trial():
    m, width = CASES[0]
    ns = list(survivors(m, width).values())
    start = process_time()
    values = ball_flow(m, width, ns)
    elapsed = process_time()-start
    errors = [abs(v-ball(reference(n, t))) for row, t in zip(values, LONG_TIMES)
              for n, v in zip(ns, row)]
    assert all(err < arb(2)**-56 for err in errors)
    moments = []
    for power in range(13):
        coefficients = [pow(i, power, ELL) for i in range(1, len(ns)+1)]
        readings = [sum(a*v for a, v in zip(coefficients, row)) for row in values]
        estimate = sum(ball(w)*v for w, v in zip(LONG_WEIGHTS, readings))
        moments.append(int((estimate+arb(1)/2).floor().unique_fmpz()) % ELL)
    positions = ranks(moments)
    assert positions == [i for i, n in enumerate(ns, 1) if proth(n)]
    print("Interval checks, worst error, recovered ranks and CPU seconds",
          len(errors), max(map(float, errors)), positions, elapsed)


if __name__ == "__main__":
    ctx.prec = 168
    ctx.threads = 1
    start = process_time()
    bounds()
    count_trials()
    rank_trial()
    print("CPU seconds", round(process_time()-start, 4))
