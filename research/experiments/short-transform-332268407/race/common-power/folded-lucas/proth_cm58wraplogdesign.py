"""Antithetic character designs for the first scaled Gaussian projection."""

from time import process_time

import numpy as np
from flint import acb, acb_poly, arb, arb_poly, ctx, fmpz

from proth_cm58wraplogcoset import EXPONENT, STEPS, channels, prime, stop
from proth_cm58wraplogscan import estimate, evaluate, mobius_correction


def aliases(max_t):
    """One prime in 5 mod 12 per exact dyadic valuation t."""
    witnesses = {}
    for t in range(2, max_t+1):
        start = 5 if t % 2 else 1
        k = next(k for k in range(start, 4096, 6) if prime(t, k))
        p = 1 + (k << t)
        assert p % 12 == 5 and (p-1) >> t == k
        witnesses[t] = p
    return witnesses


def logarithms(m, primes):
    """Strip the low bits using inverse powers of the generator."""
    modulus = 1 << m
    powers = [pow(5, -1, modulus)]
    for _ in range(m-3):
        powers.append(powers[-1]**2 % modulus)
    outputs = {}
    for p in primes:
        y = p % modulus
        x = 0
        for j, g in enumerate(powers):
            if y >> (j+2) & 1:
                y = y*g % modulus
                x |= 1 << j
        assert y == 1 and pow(5, x, modulus) == p % modulus
        outputs[p] = x
    return outputs


def design(m, logs, witnesses):
    """One odd stride and a positive polynomial with a zero for each witness."""
    stride = 1
    polynomial = arb_poly([arb(1)/2, arb(1)/2])
    for b in range(1, m-1):
        t = m-b
        x = logs[witnesses[t]]
        unit = x >> (t-2)
        assert unit % 2 == 1 and unit << (t-2) == x
        if b == 1:
            continue
        if b >= 3 and ((stride*unit >> (b-2)) & 3) in (0, 3):
            stride += 1 << (b-1)
        phase = (unit*stride) % (1 << b)
        cosine = (arb(phase)/(1 << (b-1))).cos_pi()
        assert cosine <= 0
        scale = 1/(2-2*cosine)
        polynomial *= arb_poly([scale, -2*cosine*scale, scale])
    weights = polynomial.coeffs()
    assert len(weights) == 2*(m-2) and all(w > 0 for w in weights)
    assert sum(weights).contains(1)
    return stride, weights


def verify_design(witnesses):
    m = 514
    n = 1 << (m-2)
    logs = logarithms(m, [*witnesses.values(), 233])
    stride, weights = design(m, logs, witnesses)
    blocks = [acb_poly(weights[k:k+32]) for k in range(0, len(weights), 32)]

    def value(p):
        phase = (logs[p]*stride) % n
        z = (acb(2*phase)/n).exp_pi_i()
        return acb_poly([block(z) for block in blocks])(z**32)

    errors = [abs(value(p)) for p in witnesses.values()]
    assert all(e < arb(2)**-80 for e in errors)
    survivor = value(233)
    assert abs(survivor) > arb("0.2298") and abs(survivor.real) > arb("0.1312")
    print("Maximum interval residual and 233 amplitude, real part", max(map(float, errors)),
          float(abs(survivor)), float(survivor.real))
    print("RMS over all phases", float(sum(w*w for w in weights).sqrt()))
    print("Primes, max odd multiplier, shifts, log2 smallest weight",
          len(witnesses), max(p >> t for t, p in witnesses.items()), len(weights),
          float(min(weights).log()/arb(2).log()))
    delta = arb(9)/100
    assert (arb(233)/221).log() < delta < (arb(233)/209).log()
    assert (arb(245)/233).log() < delta < (arb(257)/233).log()
    assert 221 == 13*17 and 245 == 5*7**2 and fmpz(233).is_prime()
    leakage = stop(delta)*((arb(233)/17)**2 + arb(233)**2/(12*17))
    assert arb(-111).exp()+20*arb("-55.5").exp() < arb(2)**-70
    assert 16-EXPONENT//2 < -500
    assert leakage+arb(2)**-69 < arb("0.0081")
    print("Maximum leakage inside the period", float(leakage))


def reduced(m, witnesses):
    n = 1 << (m-2)
    selected = [witnesses[t] for t in range(2, m)]
    logs = logarithms(m, selected)
    stride, weights = design(m, logs, witnesses)
    shifts = stride*np.arange(len(weights)) % n
    probabilities = np.array(list(map(float, weights)))
    coefficients = np.zeros(n)
    coefficients[shifts] = probabilities
    response = np.fft.fft(coefficients)
    assert max(abs(response[logs[p]]) for p in selected) < 1e-13
    assert abs(np.mean(abs(response)**2)-probabilities@probabilities) < 1e-14
    # Test the full and sparse readings from the same collection of transforms.
    rows = channels(m, 2)
    full = rows.mean(axis=1)
    sparse = rows[:, shifts]@probabilities
    paired = (sparse+rows[:, -shifts]@probabilities)/2
    correction = mobius_correction(m, n)
    target = next(i for i in range(n) if fmpz(1+((2+3*i) << m)).is_prime())

    def answer(row):
        y, _, curve = evaluate(row, m, correction, STEPS)
        hit = estimate(y, curve, m, STEPS)
        return None if hit is None else hit[0]

    assert answer(full) == target
    print("m, stride, shifts, complete, sparse and paired indices, maximum frequency errors",
          m, stride, len(shifts), target, answer(sparse), answer(paired),
          np.max(abs(sparse-full)), np.max(abs(paired-full)))


def tensor_checks():
    # Exhaust all choices of distinct bit positions excluding the cancelling one.
    trials = 0
    for b in range(2, 10):
        phases = np.arange(1, 1 << b, 2)
        products = np.ones((1, len(phases)))
        for j in range(2, b+1):
            factors = abs(np.cos(np.pi*phases/(1 << j)))
            products = np.vstack((products, products*factors))
        assert products.min() >= 2.0**(1-b)-1e-13
        trials += products.size
    print("Binary subproduct checks", trials)


if __name__ == "__main__":
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    witnesses = aliases(513)
    verify_design(witnesses)
    print("Prime prefix and weight controls, CPU seconds", process_time()-start)
    tensor_checks()
    for m in (5, 7, 9, 11):
        reduced(m, witnesses)
    print("CPU seconds", round(process_time()-start, 4))
