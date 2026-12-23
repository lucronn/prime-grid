"""Walsh correlation and compulsory errors in the first signed admission reply."""

from fractions import Fraction as F
from math import gcd

import numpy as np
from flint import arb, ctx

from prime_norm_window_sampler import prime_density
from prime_norm_window_sampler_admission import DEPTH, score_moment
from prime_norm_window_sampler_bulk import START_BITS, WHEEL_BITS
from prime_norm_window_sampler_occupancy import V_MAX, V_MIN, WIDTH
from prime_norm_window_sampler_votes import gross
from prime_norm_window_sampler_walsh import walsh


SIEVE_BITS = 49_000_000
NORM_BITS = 17_100


def spectral_budget():
    n = START_BITS
    assert n % 4 == 0 and WHEEL_BITS == 20
    assert F(16, 27)**4 < F(1, 8)
    # Maxima of the low- and high-band exponents, before summing the bands.
    low = arb("3.775")-2*(arb(".9")*arb(".375")*n).sqrt()
    high = arb("1.9")+arb("1.1")*2*SIEVE_BITS-n//2
    assert 2*SIEVE_BITS < 2**27
    assert low+27 < -17_160 and high+27 < -17_160
    assert NORM_BITS+60 <= 17_160
    print("per-band log2 upper bounds", float(low), float(high))

    log2 = arb(2).log()
    assert 10_750*arb(3).log() < NORM_BITS*log2
    for degree, budget in ((1870, 2*NORM_BITS), (880, NORM_BITS)):
        upper = degree*(1+(arb(n)/degree).log())/log2
        assert upper < budget
        print("degree, monomial count log2 upper", degree, float(upper))


def invalid_rates():
    w = WIDTH
    delta = arb(1)/32
    u = score_moment(24)
    rho = prime_density(arb(V_MAX))
    contrasts = 2*(w+1)-2-DEPTH
    forced = w*rho*(1-u*((w-1)/(arb(".5")-delta)**2+contrasts/(1-delta)**2))
    assert forced > arb(".00326141") and u < arb("3.281278e-7") and rho > arb("1.07e-7")
    p = arb(".00326141")
    empty = w*(arb("3.281278e-7")-arb("1.07e-7"))/(arb(".5")-delta)**2
    rate = w/(arb(V_MIN)*SIEVE_BITS*arb(2).log())
    print("forced, no-prime admission upper, rate", float(forced), float(empty), float(rate))
    for label, coefficient, error in (
        ("exact", rate, rate*arb(2)**-60),
        ("mean absolute .0001", rate, rate*arb(2)**-60+(1+rate)*arb(".0001")),
        ("RMS .01", (1+arb(2)**-60)*rate*4/3,
         4*(1+((1+arb(2)**-60)*rate).sqrt())**2*arb(".01")**2),
    ):
        assert coefficient < arb(".5")
        lower = p-(coefficient*empty+error)/(1-coefficient)
        any_bad = gross(lower)-arb("1e-9")
        assert lower > arb(".0016")
        if label == "exact":
            assert lower > arb(".0024566") and any_bad > arb(".5203")
        print(label, "one, any (four-wise)", float(lower), float(any_bad))

    # The surrogate is smooth even if the reported bit has large spectral norm.
    assert 3750*arb.pi() < NORM_BITS*arb(2).log()
    prime = arb("1.07e-7")
    energy = arb("3.281278e-7")
    rival = (w-1)*energy
    factor = arb.pi()**2/4
    signal = w*prime*(1-factor*(rival.sqrt()+delta)**2-rival/2)
    background = factor*((w*(energy-prime)).sqrt()+delta)**2
    lower = signal-rate*(background+arb(2)**-60)/(1-rate)
    any_bad = gross(lower)-arb("1e-9")
    assert lower > arb(".0025142") and any_bad > arb(".5283")
    print("modulo two: signal, background, one, any",
          float(signal), float(background), float(lower), float(any_bad))


def angle_controls():
    """Enumerate all reduced phases in small odd bands, including the pair test."""
    checked = 0
    masks = 0
    peak = 0.0
    for q in range(3, 64, 2):
        j = q.bit_length()
        for a in range(1, q):
            if gcd(a, q) > 1:
                continue
            phases = [a*2**k % q for k in range(j)]
            t = next(k for k in range(1, j) if q <= 4*phases[k] <= 3*q)
            pair = arb(1)
            for index in phases[t-1:t+1]:
                x = arb.pi()*index/q
                # The two choices are the absolute cosine and sine of x.
                pair *= abs(x.sin()) if q < 4*index < 3*q else abs(x.cos())
            assert pair**8 < arb(1)/8
            checked += 1
            if q > 15:
                continue
            size = 256
            roots = np.exp((2j*np.pi/q)*np.arange(q))
            direct = walsh(roots[(a*np.arange(size)) % q])/size
            factored = np.ones(size, dtype=complex)
            for bit in range(8):
                signs = 1-2*((np.arange(size) >> bit) & 1)
                factored *= (1+signs*roots[a*2**bit % q])/2
            peak = max(peak, float(np.max(abs(factored-direct))))
            masks += size
    assert peak < 1e-12
    print("phase pairs, factorizations, max error", checked, masks, peak)


def binary_controls():
    """Check the sign spectrum of every binary gate and small conjunctions."""
    for truth in range(16):
        signs = 1-2*((truth >> np.arange(4)) & 1)
        assert sum(abs(walsh(signs))) <= 2*len(signs)
    for bits in range(1, 11):
        signs = np.ones(2**bits, dtype=int)
        signs[-1] = -1
        assert sum(abs(walsh(signs))) == 3*len(signs)-4

    # Affine adversarial inputs, repeated gate outputs and fan-out.
    x = np.arange(256)
    parities = [(np.bitwise_count(x & mask) & 1).astype(int) for mask in (3, 85, 128, 177)]
    circuits = 0
    for first in range(16):
        ab = (first >> (parities[0]+2*parities[1])) & 1
        for second in range(16):
            wires = (ab ^ parities[2])+2*(ab ^ parities[3])
            result = (second >> wires) & 1
            bit = result ^ ab ^ parities[0]
            assert sum(abs(walsh(bit))) <= 4*len(bit)
            circuits += 1
    print("binary gates, conjunction arities, two-gate circuits", 16, 10, circuits)


def energy_controls():
    """Exact forced-error algebra against all integer event sizes in a toy space."""
    checked = 0
    for rate in (F(1, 8), F(1, 3)):
        for forced in range(1, 12):
            for empty in range(12-forced):
                for extra in range(12-forced-empty):
                    for captured in range(forced+1):
                        error = max(F(0), captured-rate*(captured+empty+extra))
                        bound = forced-(rate*empty+error)/(1-rate)
                        assert forced-captured+extra >= bound
                        checked += 1
    print("event inequalities", checked)


def phase_controls():
    """Check the smooth modulo-two surrogate at every point of a small grid."""
    unit = 64
    points = np.arange(-4*unit, 4*unit+1)
    estimate = points[:, None]+np.arange(-2, 3)[None, :]
    phase = (1-np.cos(np.pi*estimate/unit))/2
    bound = np.pi**2/4*((abs(points)+2)/unit)**2
    assert np.all(phase <= bound[:, None]+1e-14)
    for sign in (-1, 1):
        shifted = (1-np.cos(np.pi*(estimate/unit+sign)))/2
        assert np.all(shifted >= 1-bound[:, None]-1e-14)
    print("smooth phase checks", phase.size*3)


if __name__ == "__main__":
    with ctx.workprec(160):
        spectral_budget()
        invalid_rates()
        angle_controls()
        binary_controls()
        energy_controls()
        phase_controls()
