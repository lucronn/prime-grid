"""Translate one template, find up to two prime positions with one complex sum."""
from collections import Counter
from cmath import phase, rect
from itertools import combinations, product
from math import comb, cos, gcd, isqrt, lcm, pi, tau
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_circle_certified import verify
from grid_radial_seed_bounds import discrepancy, step_distribution
from grid_reciprocal_wide import (
    ANY_ROWS, B, HEIGHT, LOWER, N, T, UPPER, W_BITS, Y, position_bounds, wheel_bounds,
)
from grid_strip_holdout import small_primes


ROWS = 1100
COUNT = ROWS*T
PERIOD = COUNT+1
MIN_W = N+23-UPPER
Z_BITS = 110_600_000
BITS = 42


def campaign():
    """k=1, W the least dyadic multiple of the base wheel with qW >= BX."""
    two = arb(2)
    assert (N, HEIGHT, B, T) == (332_192_810, N+44, 2**23, 5000)
    assert MIN_W == 221_243_969 and MIN_W-W_BITS == 4_801_969
    assert 4*B == 2**25 and B > 2*T and 3*LOWER > HEIGHT
    assert COUNT == 5_500_000 and UPPER < N
    alpha = arb("0.85")
    assert discrepancy(alpha) + step_distribution(alpha) < two**-38
    assert COUNT*216697*two**-511 < two**-470
    c_min, c_max = wheel_bounds()
    low, high = position_bounds(c_min, c_max)
    log_z = Z_BITS*two.log()
    rounding = c_max*(1+log_z)**2*two**(2*Z_BITS-MIN_W)
    assert Z_BITS < N and rounding < two**-43900
    pair = 2*c_max**2*(1+two**-492)**2/log_z**2 + rounding
    mu, upper = T*low, T*high
    factorial = T*(T-1)*pair
    assert 0 < factorial < mu < upper < 1
    other = ROWS-1
    # Bounds apply also when some rows already have the extremal distribution.
    zero = (1-upper)**other
    single = other*(mu-factorial)*(1-upper)**(other-1)
    double = (other*factorial+other*(other-1)*upper**2)/2
    assert double < zero and double < 2*single
    first = mu - factorial
    hit = mu - factorial/2
    loss = two**-38 + two**-470
    prefix = 1-(1-hit)**ANY_ROWS-loss
    success = ROWS*hit*(1-hit)**other+comb(ROWS, 2)*first**2*(1-hit)**(other-1)-loss
    assert prefix > arb("0.5001882777") and success > arb("0.50008258255")
    print("Pair upper, mean lower, factorial moment upper", pair, mu, factorial)
    print("Other rows, 0 lower, 1 lower, 2 upper", zero, single, double)
    print("Any prime in prefix, one or two prime ranks in full draw", prefix, success)
    # For a fixed base residue, shared denominators have the same odd part.
    assert 32*COUNT < 15*2**24 and c_max < 64
    assert T.bit_length() == 13 and 32*ROWS*13 < 15*2**15
    assert comb(COUNT, 2) < 2**44
    print("log2 rank must exceed, conditioned and global",
          MIN_W-W_BITS+1-15, MIN_W-6-24)
    print("log2 chance of any repeated integer below", 44+6-MIN_W)


def separation():
    assert PERIOD % 2 and PERIOD % 3
    two = arb(2)
    angle = arb.pi()/PERIOD
    leakage = COUNT*(arb(1)/Y**3 + two**(-3*N//2))
    error = leakage + two.sqrt()*two**-BITS
    zero_pair = 2*(angle/2).sin()
    single_pair = 2*(angle/6).sin()
    rotations = 2*zero_pair*angle.sin()
    radii = 4*(3*angle/2).sin()*(angle/2).sin()
    assert leakage < arb("1.63e-18")
    assert 2*error < rotations < radii < single_pair < zero_pair < 1
    print("Composite leakage, error bound, half minimum separation",
          leakage, error, rotations/2)


def decode(reading, period=PERIOD):
    """Nearest radius, then nearest rotation on that circle. Ranks start at 1."""
    radius = abs(reading)
    # The pair radii decrease strictly with the short gap.
    low, high = 1, period//2
    while low < high:
        mid = (low+high)//2
        if 2*cos(pi*mid/period) > radius:
            low = mid+1
        else:
            high = mid
    choices = [(radius, None), (abs(radius-1), 0)]
    for gap in {low, max(1, low-1)}:
        choices.append((abs(radius-2*cos(pi*gap/period)), gap))
    _, gap = min(choices, key=lambda choice: choice[0])
    if gap is None:
        return []
    start = round(phase(reading)*period/tau - gap/2) % period
    if gap == 0:
        return [start] if start else []
    stop = (start+gap) % period
    return sorted((start, stop)) if start and stop else []


def check_decoder():
    rng = Random(1100)
    boundary = [1, 2, 3, T, T+1, COUNT//2, COUNT//2+1, COUNT-1, COUNT]
    pairs = list(combinations(boundary, 2))
    for gap in (1, 2, 3, PERIOD//3, PERIOD//3+1, PERIOD//2-1, PERIOD//2):
        for _ in range(96):
            start = rng.randint(1, COUNT)
            stop = (start+gap) % PERIOD
            if stop:
                pairs.append((start, stop))
    pairs.extend(rng.sample(range(1, COUNT+1), 2) for _ in range(4096))
    cases = [()] + [(i,) for i in boundary] + pairs
    perturbations = [complex(x, y)*2**-BITS for x, y in product((-1, 1), repeat=2)]
    for ranks in cases:
        point = sum(rect(1, tau*i/PERIOD) for i in ranks)
        for delta in perturbations:
            assert decode(point+delta) == sorted(ranks)
    print("Full-size address checks with perturbed coordinates", len(cases)*4)


def coefficients(q, wheel):
    """Sieve the toy coefficient sequence along the entire progression 1+qh."""
    assert 2*q*wheel < 2**20
    h = np.arange(2*wheel, dtype=np.int64)
    labels = 1+q*h
    scores = np.zeros_like(labels)
    for p in small_primes(isqrt(int(labels[-1]))):
        if q % p == 0:
            continue
        power = p
        while power < 2*q*wheel:
            multiples = slice(-pow(q, -1, power) % power, None, power)
            scores[multiples] += (p-1)**3
            labels[multiples] //= p
            power *= p
    scores += (labels-1)**3
    result = np.zeros(len(h))
    result[1:] = scores[1:]/(q*h[1:])**3
    return result


def prime_flags(q, wheel):
    """Skip every proper contribution and keep only prime labels."""
    keep = np.ones(2*wheel, dtype=bool)
    keep[0] = False
    for p in small_primes(isqrt(2*q*wheel)):
        if q % p:
            start = -pow(q, -1, p) % p
            if 1+q*start == p:
                start += p
            keep[start::p] = False
    return keep


def read_all(values, shifts, wheel, weights):
    """A circular correlation with no wrap on the chosen output indices."""
    mask = np.zeros(len(values), dtype=complex)
    offsets = wheel//np.arange(1, len(weights)+1)
    mask[-offsets] = weights
    return np.fft.ifft(np.fft.fft(values)*np.fft.fft(mask))[shifts]


def timed(action):
    elapsed = []
    for _ in range(7):
        start = process_time()
        result = action()
        elapsed.append(1000*(process_time()-start))
    return result, median(elapsed)


def toy():
    q, width, period = 101, 4, 11
    base = 2*3*5*7*lcm(*range(1, width+1))
    wheel = 2*base
    assert q*base < 5*2**16 <= q*wheel and 2*q*wheel < q**3
    shifts = np.array([c for c in range(wheel) if gcd(1+q*c, wheel) == 1])
    addresses = shifts[:, None]+wheel//np.arange(1, width+1)
    labels = 1+q*addresses
    direct, direct_ms = timed(lambda: np.array([
        bool(fmpz(int(n)).is_prime()) for n in labels.flat
    ]).reshape(labels.shape))
    unique, inverse = np.unique(labels, return_inverse=True)
    shared, shared_ms = timed(lambda: np.array([
        bool(fmpz(int(n)).is_prime()) for n in unique
    ])[inverse])
    assert np.array_equal(shared, direct)
    values, sieve_ms = timed(lambda: coefficients(q, wheel))
    flags, prime_ms = timed(lambda: prime_flags(q, wheel))
    assert np.array_equal(flags, values == 1)
    assert np.array_equal(values[addresses] == 1, direct)
    assert np.all(values[addresses][~direct] < 2/7**3)
    weights = np.exp(1j*tau*np.arange(1, width+1)/period)
    readings, fft_ms = timed(lambda: read_all(values, shifts, wheel, weights))
    sparse, sparse_ms = timed(lambda: values[addresses] @ weights)
    assert np.max(abs(sparse-readings)) < 1e-13
    print("All shifts, positions, distinct labels, prime positions",
          len(shifts), labels.size, len(unique), direct.sum())
    print("Median CPU ms, FLINT per position, unique FLINT, coefficients, flags, FFT, sparse",
          direct_ms, shared_ms, sieve_ms, prime_ms, fft_ms, sparse_ms)
    # Match shifts in a random permutation, allowing repeats between rows.
    rng = np.random.default_rng(1100)
    counts = Counter()
    verified = eligible = 0
    maximum = 0
    for first, second in enumerate(rng.permutation(len(shifts))):
        rows = [first, second]
        reading = readings[first]+weights[-1]*readings[second]
        ranks = (np.flatnonzero(direct[rows].ravel())+1).tolist()
        counts[len(ranks)] += 1
        ideal = sum(rect(1, tau*i/period) for i in ranks)
        maximum = max(maximum, abs(ideal-reading))
        if len(ranks) > 2:
            continue
        proposed = decode(reading, period)
        assert proposed == ranks
        eligible += 1
        for i in proposed:
            n = int(labels[rows].ravel()[i-1])
            assert any(verify(n, (q,), a) for a in range(2, 12))
            verified += 1
    print("Prime counts, eligible decodes, proof passes, max error",
          sorted(counts.items()), eligible, verified, maximum)
    assert (len(unique), direct.sum(), eligible, verified) == (2016, 1610, 488, 767)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 180
    campaign()
    separation()
    check_decoder()
    toy()
