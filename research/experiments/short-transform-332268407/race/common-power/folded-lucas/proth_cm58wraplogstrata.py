"""Character diffusion, exact Euler controls and first-split sign bounds."""

from math import sqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from proth_cm58wraplogtrace import M, kernel, proth, unit_grid


def sign_certificate():
    """Bound the sign advantage using matched moments and Gaussian smoothing."""
    witness = 1 + (22 << 80)
    assert witness % 24 == 17 and witness.bit_length() == 85
    assert proth(witness) and fmpz(witness).is_prime()
    assert (witness - 1) % (1 << 81) == 0
    assert M == 332_192_807 and M % 2 == 1

    # Low unscaled SD > 2^-176. The L2 tail has norm < 2^-201.
    bits = 134
    degree = 2_470_000
    assert degree * bits < M and degree % 2 == 0
    assert 2*85+5+arb("0.5") < 176
    assert arb(1)/arb(6).sqrt() + arb(2)**(201-M//3) < 1
    assert 3*bits == 402
    # For complete subgroup mixtures, add back odd powers of primes > 32.
    powers = arb(32)**-4/(3*(1-arb(32)**-8).sqrt())
    assert powers + arb(2)**-25 < arb(2)**-20
    # Split noise exceeds 0.0001 only if the centered tail exceeds 0.00009.
    assert arb(2)**(-388//2+176) < arb("0.00001")
    tail_error = arb(2)**-40 / arb("0.00009")**2

    # Bessel bound via the alternating series at 1 and the decreasing energy.
    j0 = arb(1).bessel_j(0)
    j1 = arb(1).bessel_j(1)
    assert arb("0.765") < j0 < arb("0.766")
    assert arb("0.439") < j1 < arb("0.441")
    assert (j0/2-j1)**2 + 5*j0**2/4 < arb("0.74")
    assert arb("0.74")**2 * (1+(arb(5)/6)**2) < 1

    cutoff = arb(930)
    tau = arb("0.0035")
    displacement = arb("0.00875")
    radius = displacement+arb("0.0001")
    ratio = arb(1).exp()*cutoff**2/degree
    assert ratio < arb("0.96")
    match = 2*ratio**(degree//2)/(arb.pi()*degree)
    gauss = (tau*cutoff)**2/2
    high = (-gauss).exp()/(arb.pi()*gauss)
    assert match < arb(2)**-1000
    # Two cases for the largest cosine amplitude.
    sparse = radius.sqrt().asin()/arb.pi()
    dense = radius*(1-tau.log()+(-arb("0.5")).exp())/arb.pi()
    probability = (1+(displacement/(tau*arb(2).sqrt())).erf())/2
    bound = (arb("0.5")+max(sparse, dense)+match+high)/probability+tail_error
    assert bound < arb("0.534")
    print("Witness, matched degree, max log2 samples, min log2 RMS samples",
          witness, degree, 4*M-388, 4*M-126)
    print("Sparse, dense, high-frequency and tail errors, sign bound",
          *(a.str(10) for a in (sparse, dense, high, tail_error, bound)))


def euler_controls(grid, modulus, limit):
    """Accumulate all terms for p <= limit and p^a <= 2^64."""
    by_residue = np.zeros(modulus)
    primes = np.ones(limit+1, dtype=bool)
    for p in range(2, limit+1):
        if not primes[p]:
            continue
        primes[p*p::p] = False
        if p < 5:
            continue
        n = p
        exponent = 1
        while n <= 2**64:
            by_residue[n % modulus] += 1/(exponent*n*n)
            exponent += 1
            n *= p
    return np.fft.fftn(by_residue[grid])


def check_direct(q, truth):
    """Independent prime list at k < 60000. Higher powers require k >= q^2."""
    cutoff = 60_000
    assert q*q > cutoff
    total = 0
    for k in range(2, cutoff, 3):
        n = 1+k*q
        if fmpz(n).is_prime():
            total += (-1)**k * (q/n)**2
    bound = 1/cutoff**2+1/(3*cutoff)
    assert abs(total-truth) <= bound+1e-6
    assert abs(total) > bound and total*truth > 0


def benchmark(m):
    q = 1 << m
    grid = unit_grid(2*q)
    logs = np.log1p(np.fft.fftn(kernel(grid, 6*q, 2)))
    phase = np.fft.ifftn(grid == 1+2*q)*grid.size
    raw = (phase*logs).real[:, :, 1::2]
    truth = q*q*raw.mean()
    check_direct(q, truth)
    cutoff = min(q-1, 16_384)
    controls = euler_controls(grid, 6*q, cutoff)
    # All p <= cutoff < q have exactly zero contribution in the contrast.
    removed = (phase*controls).real[:, :, 1::2]
    assert abs(q*q*removed.mean()) < 1e-6
    clean = raw-removed
    # Average both signs and both mod-3 characters. The next axis has
    # 128 points in a coset of cyclic shifts of order dividing 128.
    blocks = clean.reshape(2, 2, 128, -1).mean(axis=(0, 1))
    full = blocks.mean(axis=0)
    eigenvalues = np.cos(np.pi*np.arange(128)/128)**2
    heat = np.fft.ifft(np.fft.fft(blocks, axis=0)*eigenvalues[:, None]**1024,
                       axis=0).real
    # Heat on nested subgroups, with time log(2) per generator I-P_j.
    nested = blocks.copy()
    for j in range(3, 10):
        views = nested.reshape(1 << (j-2), -1)
        views[:] = (views+views.mean(axis=0))/2
    assert max(abs(q*q*x.mean()-truth) for x in (clean, heat, nested, full)) < 1e-6
    assert np.std(full) <= np.std(heat)+1e-16
    # Validate the heat kernel by 1024 literal lazy steps on one coset.
    walk = blocks[:, 0].copy()
    for _ in range(1024):
        walk = (np.roll(walk, 1)+2*walk+np.roll(walk, -1))/4
    assert np.max(abs(walk-heat[:, 0])) < 1e-15
    errors = [q*q*x.std()/sqrt(512) for x in (raw, clean)]
    errors.extend(q*q*x.std() for x in (heat, nested, full))
    print("m, control, true split, scaled RMS (raw, clean, lazy, nested, projected), correct projected shifts",
          m, cutoff, round(truth, 8), *(f"{x:.7g}" for x in errors),
          int(np.count_nonzero(full*truth > 0)), "/", len(full))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    sign_certificate()
    for exponent in (11, 13, 15, 17):
        benchmark(exponent)
    print("CPU seconds", round(process_time()-started, 5))
