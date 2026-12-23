"""Uniform character draws for the signed, frequency-filtered finite logarithm."""

from math import ceil, exp, log, pi, sqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from proth_cm58wraplogscan import EXPONENT, PERIOD, SCANS, WIDE, mobius_correction, unit_grid

IMAGE = 4_111_759
ORDER = 1 << 23
BAND = 1600


def near_prime(y):
    """Choose a small witness by a floating search. The proof checks its distance with balls."""
    left = int(y)
    right = left+1
    while not fmpz(left).is_prime():
        left -= 1
    while not fmpz(right).is_prime():
        right += 1
    return min((left, right), key=lambda p: abs(log(y/p)))


def certify_grid(phase, steps):
    sigma = arb(1)/steps
    first = -steps-1
    last = int((steps*arb(WIDE).log()-arb("11.5")).ceil().unique_fmpz())
    rows = []
    for k in range(first, last+1):
        u = arb(k)/steps
        p = near_prime(float((phase+u).exp()))
        assert p < 2**35 and fmpz(p).is_prime()
        distance = abs(phase+u-arb(p).log())*steps
        assert (distance+arb(1)/2)*sigma < arb("0.75")
        scale = 2*(arb(3).log()+u-arb(p).log())
        grid = scale - distance**2/2
        cell = scale - sigma - (distance+arb(1)/2)**2/2
        assert grid.exp() > arb(2)**-20 and cell.exp() > arb(2)**-23
        rows.append((float(grid/arb(2).log()), float(cell/arb(2).log()), k, p))
    print("Steps, cells, largest witness, minimum on-grid and cell log2 weights",
          steps, len(rows), max(r[3] for r in rows), min(r[0] for r in rows), min(r[1] for r in rows))


def certify_residual(phase, steps, last):
    sigma = arb(1)/steps
    z = 2*arb.pi()*sigma*last/PERIOD
    tail = (2/arb.pi()).sqrt()*(-z*z/2).exp()/z
    distant = 4*(-arb("0.75")**2/(2*sigma**2)).exp()
    low = (3*WIDE)**2*(tail+distant)/8
    high = 4*9*WIDE*(-phase-arb("55.25")).exp()
    d = 3*arb(2)**EXPONENT
    signed = 8*(3*WIDE)**2/(d-1)
    alpha = arb.pi()**2/9
    assert -(2-alpha).log() < arb(1)/8
    assert 1+alpha/(1-alpha/(d-1)) < 4
    assert low+high+signed < arb(2)**-52
    print("Steps, residual log2 bound", steps, float((low+high+signed).log()/arb(2).log()))


def probability_bounds():
    assert 37*ORDER < EXPONENT
    assert arb("1.5").exp() < 5
    assert 2*(3*WIDE)**2/8 < 2**58
    # J_0 at one, and the derivative of sqrt(x) J_0(x) there.
    j0, j1 = arb(1).bessel_j(0), arb(1).bessel_j(1)
    energy = j0**2 + (j0/2-j1)**2
    assert energy < arb("0.6") and energy*(arb(1)/4).exp() < arb("0.78")
    assert arb("0.78")**2*arb("1.5") < 1
    # Matched moments give this error bound for both characteristic functions together.
    remainder = 2*(arb(1).exp()*BAND**2/ORDER)**(ORDER//2)
    assert remainder < arb(2)**-100
    radius = arb(2)**-15
    loss = 1-(BAND*radius)**2/12
    noise = arb(2)**-24
    rare_dc = arb(2)**(200-EXPONENT)
    single = (arb(8)/(3*arb(BAND).sqrt())+remainder)/loss + noise + rare_dc
    four = (2*arb.pi()/BAND+remainder)/loss + noise + rare_dc
    large = (3*arb.pi()).sqrt()/BAND/loss
    assert single < arb("0.067") and max(four, large) < arb("0.004")
    assert 2*BAND*2**85 < 2**100
    print("Probability bounds for one, four, large batches", float(single), float(four), float(large))


def later_image():
    """A lower bound that survives arbitrary adjustments on 2^128 residue classes."""
    gap = arb(1)/64
    assert 5+arb(WIDE).log()+112 < 137
    difference = gap.exp()*115/(115+gap) - 1 - arb("1.2762")/115
    count = arb(115).exp()*difference/137
    assert difference > arb(1)/256 and count > 2**149
    assert (137+gap).exp() < 2**198 and 3*(-117-gap).exp() > arb(2)**-168
    # Error in a single unaltered cold, inverse or prime class after dividing by Q^2.
    d = 3*arb(2)**EXPONENT
    error = (3*WIDE)**2*(2*(arb(2)**198/d)**2+8/(d-1))
    assert error < arb(2)**-500
    assert 148-2*340-2 == -534
    print("Later-image log2 prime count lower bound, residual variance exponent",
          float(count.log()/arb(2).log()), 4*EXPONENT-534)


def moment_control():
    """Check the first four real character moments for two genuinely distinct small terms."""
    q = 1 << 13
    assert 7**4 < q
    weights = np.zeros(3*q)
    weights[5], weights[7] = 1, 2
    terms = np.fft.fftn(weights[unit_grid(q)]).real
    terms[1] *= -1
    expected = [0, 2.5, 0, 3*2.5**2-3*(1+2**4)/8]
    observed = [np.mean(terms**j) for j in range(1, 5)]
    assert max(abs(x-y) for x, y in zip(observed, expected)) < 1e-12
    print("Exact character population moments", [round(float(v), 8) for v in observed])


def finite_control(m, steps, period, last):
    """Keep an individual draw fixed over all Fourier modes, then sample the exact population."""
    q = 1 << m
    d = 3*q
    size = q//4
    ns = [1+((2+3*i) << m) for i in range(size)]
    first = next(i for i, n in enumerate(ns) if fmpz(n).is_prime())
    u = round(steps*log(ns[first]/d))/steps
    x = d*exp(u)
    grid = unit_grid(q)
    assert grid[1, 0, 0] == 1+2*q
    amplitude = 1/grid.astype(float)**2
    amplitude[0, 0, 0] = 0
    phase = (-2j*pi/period)*np.log(grid)
    # Generate log A at positive frequencies. Negative modes use the conjugate character.
    population = np.zeros(grid.shape)
    reverse = (-np.arange(grid.shape[-1])) % grid.shape[-1]
    for j in range(0, last+1, 64):
        h = np.arange(j, min(j+64, last+1))
        kernel = sqrt(2*pi)/(steps*period) * np.exp(-0.5*(2*pi*h/(steps*period))**2)
        rotations = np.exp((2j*pi*log(x)/period)*h)
        data = amplitude*np.exp(h[:, None, None, None]*phase)
        logs = np.log1p(np.fft.fftn(data, axes=(1, 2, 3)))
        terms = (logs*(kernel*rotations)[:, None, None, None]).real
        population += np.sum(terms, axis=0)
        other = np.sum(terms[1 if j == 0 else 0:], axis=0)
        population += other[..., reverse]
    population[1] *= -1
    population *= x*x
    corrections = mobius_correction(m, size)
    delta = np.log(x/np.asarray(ns))
    extra = corrections @ np.exp(2*delta-0.5*(steps*delta)**2)
    truth = population.mean()+extra
    expected = np.array([fmpz(n).is_prime() for n in ns]) @ np.exp(2*delta-0.5*(steps*delta)**2)
    dc = population.flat[0]/q
    rest = population.ravel()[1:]*(q-1)/q
    assert abs(dc+rest.mean()+extra-truth) < 1e-8
    assert abs(truth-expected) < (1e-5 if period == PERIOD else .05)
    rng = np.random.default_rng(110121+period+steps)
    estimates = dc+extra+rng.choice(rest, (4096, 32)).mean(axis=1)
    rms = rest.std()/sqrt(32)
    empirical = np.sqrt(np.mean((estimates-truth)**2))
    print("m, steps, period, modes, full result, direct result, RMS32, measured RMS, within one / 4096",
          m, steps, period, last+1, *(round(float(t), 7) for t in (truth, expected, rms, empirical)),
          np.count_nonzero(abs(estimates-truth) < 1))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    phase = EXPONENT*arb(2).log()+arb(3).log()-IMAGE*PERIOD
    assert 4 < phase < 5
    assert phase-1-arb(1)/21 > arb(3)
    assert phase+arb(WIDE).log()+arb("0.75") < 37*arb(2).log()
    print("Actual logarithmic phase and first alias multiplier", float(phase), float(phase.exp()))
    for steps, last, _ in SCANS:
        certify_grid(phase, steps)
        certify_residual(phase, steps, last)
    probability_bounds()
    later_image()
    moment_control()
    for steps, last, _ in SCANS:
        finite_control(9, steps, PERIOD, last)
        finite_control(9, steps, 5, ceil(last*5/PERIOD))
    print("CPU seconds", round(process_time()-start, 6))
