"""Coherent Fourier sampling controls for the light-wheel Selberg score."""

from math import gcd, isqrt, lcm, pi

import numpy as np

from prime_norm_window_turns import proof


def small_weights(level):
    """Ordinary sieve for the deliberately small frequency denominators."""
    mu = [1]*(level+1)
    phi = list(range(level+1))
    for p in range(2, level+1):
        if phi[p] != p:
            continue
        for n in range(p, level+1, p):
            phi[n] -= phi[n]//p
            mu[n] *= -1
        for n in range(p*p, level+1, p*p):
            mu[n] = 0
    return mu, phi


def progression(depth, length):
    d = 3**depth
    step = 56*d
    offset = next(n for n in range(1, step, d) if n % 8 == 5 and n % 7 == 2)
    first = step*length+offset
    last = first+step*(length-1)
    assert last < d**3 and gcd(first, step) == 1

    # Exhaustive ground truth on the progression, independently of the score.
    limit = isqrt(last)
    assert first > limit
    primes = np.ones(limit+1, dtype=bool)
    primes[:2] = False
    for p in range(2, isqrt(limit)+1):
        if primes[p]:
            primes[p*p::p] = False
    prime = np.ones(length, dtype=bool)
    for p in np.flatnonzero(primes).tolist():
        if step % p:
            start = -first*pow(step, -1, p) % p
            prime[start::p] = False
    return first, step, prime


def exact_scores(first, step, length, active, mu, phi):
    """Use c_q(n)=sum_{d|q,d|n} d mu(q/d), in integer units."""
    scale = lcm(*(phi[q] for q in active))
    upper = sum(scale//phi[q]*sum(d for d in range(1, q+1) if q % d == 0)
                for q in active)
    assert upper < 2**63
    numerator = np.zeros(length, dtype=np.int64)
    for q in active:
        weight = mu[q]*(scale//phi[q])
        for d in range(1, q+1):
            if q % d == 0:
                start = -first*pow(step, -1, d) % d
                numerator[start::d] += weight*d*mu[q//d]
    return numerator, scale


def synthesis(first, step, length, active, mu, phi, radius):
    """Accumulate exact and clipped DFT coefficients, normalized by length."""
    offsets = np.arange(-length//2, length//2)
    base = np.expm1(-2j*pi*offsets/length)
    full = np.zeros(length, dtype=complex)
    packets = np.zeros_like(full)
    last_nonconstant = 0j
    missing_conjugates = np.zeros_like(full)
    no_offset = np.zeros_like(full)
    mixed = np.zeros_like(full)
    occupied = np.zeros(length, dtype=bool)
    probes = np.array([0, 1, length//3, length-1])
    mixed_check = np.zeros(len(probes))
    tones = 0
    for q in active:
        for a in range(q):
            if gcd(a, q) != 1:
                continue
            tones += 1
            carrier = a*step % q
            center = (length*carrier+q//2)//q
            delta = (length*carrier-center*q)/q
            coefficient = mu[q]*np.exp(2j*pi*(a*first % q)/q)/phi[q]
            if q == 1:
                # The only on-grid tone. Its geometric quotient is removable.
                full[0] = 1
                bins = np.array([0])
                values = np.array([1.+0j])
            else:
                # Ratio exp(2 pi i (delta-offset)/L), including both endpoints.
                shift = np.expm1(2j*pi*delta/length)
                divisor = length*((1+shift)*base+shift)
                wave = np.expm1(2j*pi*delta)/divisor
                full += coefficient*np.roll(wave, center-length//2)
                last_nonconstant += coefficient*np.exp(2j*pi*(delta-carrier/q))
                local = np.arange(-radius, radius+1)
                local = local[abs(local-delta) <= radius]
                bins = (center+local) % length
                values = wave[length//2+local]
            assert not occupied[bins].any()
            occupied[bins] = True
            scaled = coefficient*values
            packets[bins] = scaled
            no_offset[bins] = mu[q]*values/phi[q]
            if 2*carrier <= q:
                missing_conjugates[bins] = scaled
            # This negative control adds probabilities instead of amplitudes.
            # Packet autocorrelations are short and include every within-tone pair.
            lags = np.arange(1-len(bins), len(bins))
            mixed[lags] += np.correlate(scaled, scaled, mode='full')
            samples = np.exp(2j*pi*np.outer(probes, bins)/length) @ scaled
            mixed_check += abs(samples)**2
    assert tones == sum(phi[q] for q in active)
    # Stop the nonconstant tones before site L-1, retaining its DFT bin phase.
    missing_last = full-last_nonconstant*np.exp(2j*pi*np.arange(length)/length)/length
    assert np.max(abs(packets-packets[(-np.arange(length)) % length].conj())) < 1e-11
    mixture = np.fft.ifft(mixed)*length
    assert np.max(abs(mixture.imag)) < 1e-10 and min(mixture.real) > 0
    assert np.max(abs(mixture[probes]-mixed_check)) < 1e-9
    controls = {
        'dephased': abs(packets),
        'no offset': no_offset,
        'no conjugates': missing_conjugates,
    }
    return full, packets, missing_last, mixture.real, controls, tones, int(occupied.sum())


def distribution(spectrum):
    mass = abs(np.fft.ifft(spectrum))**2
    return mass/mass.sum()


def tv(p, q):
    return float(abs(p-q).sum()/2)


def run(depth, bits, level, radius):
    length = 1 << bits
    assert length/level**2 > 2*radius
    first, step, prime = progression(depth, length)
    mu, phi = small_weights(level)
    active = [q for q in range(1, level+1) if mu[q] and gcd(q, step) == 1]
    numerator, scale = exact_scores(first, step, length, active, mu, phi)
    prime_score = sum(scale//phi[q] for q in active)
    assert np.all(numerator[prime] == prime_score)
    total = sum(int(x)**2 for x in numerator)
    prime_mass = int(prime.sum())*prime_score**2/total
    reference = numerator.astype(float)**2/total

    full, packets, short, mixed, controls, tones, bins = synthesis(
        first, step, length, active, mu, phi, radius)
    scores = np.fft.ifft(full)*length
    error = float(np.max(abs(scores-numerator/scale)))
    assert error < 1e-10
    assert np.array_equal(np.rint(scores.real*scale).astype(np.int64), numerator)
    assert tv(distribution(full), reference) < 1e-11
    clipped = distribution(packets)
    clipped_prime = float(clipped[prime].sum())
    distance = tv(clipped, reference)
    relative = float(np.linalg.norm(packets-full)/np.linalg.norm(full))
    assert abs(clipped_prime-prime_mass) <= distance+1e-12
    assert distance <= relative+1e-12
    shortened = np.fft.ifft(short)*length
    assert np.max(abs(shortened[:-1]-scores[:-1])) < 1e-10
    assert abs(shortened[-1]-1) < 1e-10 and abs(shortened[-1]-scores[-1]) > .01
    wrong = {name: tv(distribution(spectrum), reference) for name, spectrum in controls.items()}
    wrong['incoherent'] = tv(mixed/mixed.sum(), reference)
    assert min(wrong.values()) > .01

    checks = {0, length-1}
    for status in (prime, ~prime):
        subset = np.flatnonzero(status)
        checks.update(subset[np.argsort(clipped[subset])[-4:]].tolist())
    for j in checks:
        assert proof(first+j*step, depth) == bool(prime[j])
    print('population', (depth, length, level, radius), 'start', first, 'step', step,
          'primes', int(prime.sum()), 'tones', tones, 'bins', bins, 'proof checks', len(checks))
    print('max score error', error, 'relative L2', relative, 'TV', distance)
    print('prime mass', 'uniform', float(prime.mean()), 'exact', prime_mass,
          'packets', clipped_prime, 'two packet draws', 1-(1-clipped_prime)**2)
    print('TV controls', {key: round(value, 7) for key, value in wrong.items()})


if __name__ == '__main__':
    run(6, 12, 13, 4)
    run(7, 14, 23, 8)
    run(8, 15, 31, 12)
    run(8, 16, 55, 8)
