"""Test all outcomes and coherent reflections for a quadratic heat sampler."""

from math import acos, cos, gcd, isqrt, pi, sin, sqrt

import numpy as np
from flint import ctx, fmpz


def modes(n):
    """Use positive frequencies up to six heat radii, omitting multiples of n."""
    k = np.arange(1, isqrt(36*n)+1, dtype=np.int64)
    k = k[k % n != 0]
    weights = np.exp(-pi*k*k/n)
    return k, weights/weights.sum(), np.gcd(k, n)


def check_transform(n):
    k, prior, factors = modes(n)
    bad = factors > 1
    u = np.arange(n)
    phase = np.exp(2j*pi*((k[:, None]*(u*u % n)) % n)/n)
    amplitudes = np.fft.ifft(phase, axis=1)
    corrected = amplitudes.copy()
    expected = np.zeros(amplitudes.shape)
    for i, (frequency, g) in enumerate(zip(k.tolist(), factors.tolist())):
        m, a = n//g, frequency//g
        exponent = -pow(4*a, -1, m)*np.arange(m)**2 % m
        unit = int(fmpz(a).jacobi(m)) * (1 if m % 4 == 1 else 1j)
        corrected[i, ::g] *= np.conj(unit*np.exp(2j*pi*exponent/m))
        expected[i, ::g] = 1/sqrt(m)
    errors = [np.max(np.abs(corrected-expected))]
    joint = prior[:, None]*np.abs(amplitudes)**2
    delta = prior[bad].sum()
    for width in (1, isqrt(n), n//2, n):
        predicted = prior @ (factors*((width+factors-1)//factors))/n
        errors.append(abs(joint[:, :width].sum()-predicted))
    success = bad[:, None] | (np.gcd(u, n) > 1) & (u > 0)
    alpha = sum(gcd(j, n) > 1 for j in range(1, n))/n
    errors.append(abs(joint[success].sum()-(delta+(1-delta)*alpha)))

    base = np.sqrt(prior[:, None]/n)*np.ones(n)
    state = corrected*np.sqrt(prior[:, None])
    raw = amplitudes*np.sqrt(prior[:, None])
    overlap = float(prior @ (1/np.sqrt(factors)))
    errors.extend((abs(np.vdot(base, state)-overlap), abs(np.vdot(base, raw)-1/sqrt(n))))
    reflected = 2*np.vdot(base, state)*base-state
    hit = np.sum(np.abs(reflected[bad])**2)
    predicted = 1-(1-delta)*(2*overlap-1)**2
    errors.append(abs(hit-predicted))
    if delta <= 0.25:
        assert predicted <= 1-(1-delta)**6+1e-13
    angle = acos(min(1.0, overlap))
    current = state.copy()
    for r in range(4):
        errors.append(abs(np.vdot(base, current)-cos((2*r+1)*angle)))
        flag = 1-abs(np.vdot(base, current))**2
        errors.append(abs(flag-sin((2*r+1)*angle)**2))
        current = 2*np.vdot(base, current)*base-current
        current = 2*np.vdot(state, current)*state-current
    return len(k), max(errors)


def rates(p, q):
    assert p < q and fmpz(p).is_prime() and fmpz(q).is_prime()
    n = p*q
    _, prior, factors = modes(n)
    delta = prior[factors > 1].sum()
    alpha = (p+q-2)/n
    c = prior @ (1/np.sqrt(factors))
    zero_and_factor = prior @ (factors*(factors > 1))/n
    joint = delta+(1-delta)*alpha
    reflected = 1-(1-delta)*(2*c-1)**2
    assert 1-c*c <= 1-(1-delta)**2
    assert reflected <= 1-(1-delta)**6
    print(n, *(f"{v:.9g}" for v in (zero_and_factor, delta, joint,
                                      1-c*c, reflected, 1-(1-delta)**6)))


if __name__ == "__main__":
    ctx.threads = 1
    checks = [check_transform(n) for n in range(3, 258, 2)]
    largest = max(err for _, err in checks)
    assert largest < 2e-12
    print("Odd moduli, Fourier rows, maximum error", len(checks),
          sum(count for count, _ in checks), largest)
    print("n, zero and factor, mode, either register, flag, reflected mode, six draws")
    for pair in ((7, 11), (97, 101), (1009, 1013), (10007, 10009)):
        rates(*pair)
