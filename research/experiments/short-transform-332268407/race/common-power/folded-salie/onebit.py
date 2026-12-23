"""Recover a factor from one threshold bit of a hypothetical coarse phase evaluator."""

from collections import Counter
from math import ceil, gcd, log
from pathlib import Path
from random import Random
import json
import sys

from flint import acb, arb, ctx
from circuit import check, salie_state
from filter import cos_phase


def controls(n):
    """Supply test data with known roots. Check the phase on every unit separately."""
    roots = [x for x in range(2, n-1) if x*x % n == 1]
    assert len(roots) == 2 and sum(roots) == n
    wave, phi = salie_state(n)
    inv4 = pow(4, -1, n)
    threshold = arb(31).sqrt()/4
    signs = []
    strengths = []
    for t in range(n):
        value = 2*cos_phase(t*roots[0], n)
        if gcd(t, n) == 1:
            transformed = -acb(0, 1)*arb(phi).sqrt()*wave[t*t*inv4 % n]
            check(transformed, value + 2*cos_phase(t, n))
        # Move toward the wrong decision, subject to error 1/4.
        cosine = value*value/2 - 1
        assert abs(cosine) > arb(2)**-90
        perturbed = abs(value) - arb(1)/4 if cosine > 0 else abs(value) + arb(1)/4
        assert abs(perturbed - threshold) > arb(2)**-90
        signs.append(1 if perturbed > threshold else -1)
        strengths.append(float(abs(cosine)))
    # On another 1% of the grid, flip the strongest correct readings.
    for t in sorted(range(n), key=strengths.__getitem__, reverse=True)[:n//100]:
        assert strengths[t] > 0.9
        signs[t] *= -1
    return signs, 2*roots[0] % n, phi


def fourier(signs, peak):
    n = len(signs)
    amplitudes = acb.dft(signs)
    power = [(z.real*z.real + z.imag*z.imag)/(n*n) for z in amplitudes]
    check(sum(power), 1)
    paired = power[peak] + power[-peak]
    assert paired > arb("0.56")
    for k in (peak, n-peak):
        assert 1 < gcd(k-2, n) < n
    return int((paired*10**6).floor().unique_fmpz())


def estimate_bins(n, read, width, bins, samples, rng):
    """Use the same random triples in every bin of this level."""
    differences = Counter()
    for _ in range(samples):
        t = rng.randrange(n)
        shift = rng.randrange(width//4) - rng.randrange(width//4)
        differences[shift] += read(t)*read((t+shift) % n)

    # Quantize cosines to error below 0.001 and accumulate as integers.
    scale = 2048
    weights = {}
    kept = set()
    for j in bins:
        total = 0
        for shift, count in differences.items():
            angle = j*shift % width
            if angle not in weights:
                cosine = cos_phase(angle, width)
                weight = round(float(cosine)*scale)
                assert abs(arb(weight)/scale - cosine) < arb("0.001")
                weights[angle] = weight
            total += count*weights[angle]
        if 5*total >= scale*samples:
            kept.add(j)
    return kept


def classical(n, read):
    # Only queries to read(t) and the modulus are provided to the decoder.
    rng = Random(n)
    levels = n.bit_length()
    budget = 4 + 78*(levels - 1)
    samples = ceil(2*log(2*budget/0.01) / 0.049**2)
    bins = set(range(4))
    counts = []
    for level in range(levels):
        width = 4 << level
        kept = estimate_bins(n, read, width, bins, samples, rng)
        assert 0 < len(kept) <= 26
        counts.append(len(kept))
        bins = {(2*j+offset) % (2*width) for j in kept for offset in (-1, 0, 1)}
    for j in sorted(kept):
        k = (j*n + width//2)//width
        divisor = gcd(k-2, n)
        if 1 < divisor < n:
            return dict(factor=divisor, calls=2*samples*levels, retained=counts)
    raise ArithmeticError("no factor recovered")


def example(n):
    signs, peak, checked = controls(n)
    recovery = classical(n, signs.__getitem__)
    return dict(n=n, unit_checks=checked, peak_pair_ppm_floor=fourier(signs, peak),
                classical=recovery)


def bounds():
    pi = arb.pi()
    c = arb(31).sqrt()/16
    integral = 2/pi * (2*(1-c*c).sqrt() - 1)
    lower = integral - arb(8)/1024 - arb("0.02")
    assert 2*lower**2 > arb("0.56")
    nearest = lower**2 * ((pi/8).sin()/(pi/8))**2
    assert nearest > arb("0.265")
    return dict(minimum_n=1024, threshold="sqrt(31)/4", tolerance="1/4",
                max_corrupt_fraction="1/100", paired_mass_floor_ppm=560000,
                nearest_bin_lower_ppm=265000, classical_failure_upper="1/100")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("use assertions and reserve --record for the first run")
    ctx.prec = 160
    ctx.threads = 1
    result = dict(bounds=bounds(), controls=[example(n) for n in (2623, 3775, 5887, 12031)])
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert result == json.loads(path.read_bytes())
    print(result)
