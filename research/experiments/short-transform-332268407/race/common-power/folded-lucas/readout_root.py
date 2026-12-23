"""Recover a modular square root from a shifted-pair sign predictor."""

from fractions import Fraction
import json
from math import isqrt
from random import Random

from flint import acb, arb, ctx, fmpz

from shift_test import HERE, M, negative, shifted_count


def predictor(z, p):
    """The expensive positive control from shift_test.py, given only a square."""
    r = pow(z, (p + 1) // 4, p)
    return -1 if negative(r, p) != negative(2 * r, p) else 1


def decode(frequency, square, inverse, p):
    """A successful measurement gives the ordinary square of a small integer."""
    residue = frequency**2 * inverse % p
    d = isqrt(residue)
    if not d or d * d != residue:
        return None
    root = frequency * pow(d, -1, p) % p
    assert root * root % p == square
    return root


def probability_ppm(value):
    rounded = (10**6 * value + arb("0.5")).floor().unique_fmpz()
    assert rounded is not None
    return int(rounded)


def quantum_control(sample):
    p = sample["n"]
    length = sample["shifts"]
    band = 16
    assert fmpz(p).is_prime() and p % 8 == 7
    assert 2 * band * length == p + 1 and band * band < p
    square = 2
    inverse = pow(square, -1, p)

    # Build the oracle state directly from z u². Independently construct the
    # unscaled signal from the two cosine signs, with no exponentiation.
    state = [predictor(square * u * u % p, p) for u in range(p)]
    g = [1 if negative(t, p) == negative(2 * t, p) else -1 for t in range(p)]
    hits = shifted_count(bytearray(value < 0 for value in g), length)
    assert hits == sample["passes"]["root"] and 20 * hits >= 19 * p * length
    root = pow(square, (p + 1) // 4, p)
    assert root**2 % p == square
    assert all(state[u] == g[root * u % p] for u in range(p))

    transformed = acb.dft(state)
    original = acb.dft(g)
    total, inside, recovered = arb(0), arb(0), arb(0)
    tolerance = arb(2) ** -96
    for k, amplitude in enumerate(original):
        frequency = k * root % p
        assert abs(amplitude - transformed[frequency]) < tolerance
        mass = (abs(transformed[frequency]) / p)**2
        total += mass
        candidate = decode(frequency, square, inverse, p)
        small = min(k, p - k)
        if small % 2 and small < band:
            assert candidate in (root, p - root)
            inside += mass
        expected = 0 < small and small * small < p
        assert (candidate is not None) == expected
        if candidate is not None:
            recovered += mass
    assert abs(total - 1) < tolerance and 10 * inside > 7

    # For the first prime, recover the exact pair count by an independent
    # inverse transform of the actual probability spectrum. Check every
    # nonzero square and every guaranteed frequency by integer arithmetic.
    all_squares = 0
    if p == 1279:
        spectrum = [abs(v)**2 / p for v in transformed]
        correlation = acb.dft(spectrum)
        first = (p + 1 - length) // 2
        summed = sum(correlation[s * pow(root, -1, p) % p] for s in range(first, first + length))
        assert abs(summed - (p * length - 2 * hits)) < tolerance
        for x in range(1, (p + 1) // 2):
            z = x * x % p
            for k in range(-band + 1, band, 2):
                assert decode(k * x % p, z, pow(z, -1, p), p) in (x, p - x)
                all_squares += 1
    return dict(p=p, square=square, shifts=length, hits=hits, pairs=p * length,
                band_ppm=probability_ppm(inside), recovered_ppm=probability_ppm(recovered),
                all_square_decodes=all_squares)


def phase_tick(value):
    """Use 1024 ticks per turn, avoiding the negative-real branch cut."""
    if value.real < 0:
        return (phase_tick(-value) + 512) % 1024
    angle = value.arg() * 512 / arb.pi()
    tick = round(float(angle))
    assert abs(angle - tick) < 1
    return tick % 1024


def majority(ticks):
    """Find the midpoint of the arc of possible majority centers."""
    ends = {(tick + offset) % 1024 for tick in ticks for offset in (-128, 128)}
    good = [v for v in ends if 2 * sum((tick - v + 128) % 1024 <= 256
                                       for tick in ticks) > len(ticks)]
    if not good:
        return None
    unwrapped = [good[0] + (v - good[0] + 512) % 1024 - 512 for v in good]
    assert max(unwrapped) - min(unwrapped) <= 256
    return Fraction(min(unwrapped) + max(unwrapped), 2048) % 1


def recover_frequency(phases, p):
    value = phases[-1]
    for estimate in reversed(phases[:-1]):
        # Choose the half-lift nearest the phase estimate, modulo one.
        value = (value + round(2 * estimate - value)) / 2 % 1
    return round(value * p) % p


def classical_control():
    """A small hash and phase recovery with every bin tested blindly."""
    p, square, bins, repeats = 1279, 2, 64, 9
    rng = Random(91)
    width = p.bit_length()
    a, b = rng.randrange(p), rng.randrange(p)
    weights = [acb(0, 2 * arb.pi() * (b * j % p) / p).exp() for j in range(bins)]

    def transform(v):
        values = [predictor(square * (v + a * j)**2 % p, p) for j in range(bins)]
        return acb.dft([weight * value for weight, value in zip(weights, values)])

    ticks = [[[] for _ in range(width)] for _ in range(bins)]
    for _ in range(repeats):
        v = rng.randrange(p)
        base = transform(v)
        for j in range(width):
            shifted = transform(v + (1 << j))
            for c in range(bins):
                ticks[c][j].append(phase_tick(shifted[c] * base[c].conjugate()))

    successes = []
    for c, readings in enumerate(ticks):
        phases = [majority(row) for row in readings]
        if None in phases:
            continue
        frequency = recover_frequency(phases, p)
        root = decode(frequency, square, pow(square, -1, p), p)
        if root is not None:
            successes.append((c, frequency, root))
    assert successes
    return dict(p=p, square=square, bins=bins, repeats=repeats, offset_step=a, modulation=b,
                calls=(width + 1) * bins * repeats, successful_bins=len(successes),
                frequencies=sorted({frequency for _, frequency, _ in successes}),
                roots=sorted({root for _, _, root in successes}))


def costs():
    width, band, bins = M + 31, 1 << 19, 1 << 29
    assert width == 332192839 and 2 * 32 < width - 1
    # The wider |k| ≤ 2^32 band has |K| < 2^-13 outside it.
    wide = 1 - Fraction(1, 10) / (1 - Fraction(1, 8192))
    assert wide > Fraction(89998, 100000)
    assert Fraction(7, 10 * band) > Fraction(1, 1 << 20)
    assert 3 + width < 1 << 29 and 2 * (29 + 10) == 78
    assert 4 * arb("0.7") / arb.pi()**2 > arb("0.25")
    assert 256 * band == bins // 4
    assert (arb.pi() * (arb(1) / 8 - arb(1) / 1024)).sin() > arb(3) / 8
    repeats = int((8 * arb(4 * width).log()).ceil().unique_fmpz())
    assert width * (-arb(repeats) / 8).exp() < arb(1) / 4
    calls = (width + 1) * bins * repeats
    return dict(width=width, band=band, wide_band=1 << 32, wide_mass_lower=str(wide),
                bins=bins, repetitions=repeats, classical_calls=calls,
                serial_years_at_108ms_floor=calls * 108 // (1000 * 365 * 86400))


def run():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    ctx.prec = 160
    samples = json.loads((HERE / "shift_test.json").read_bytes())["result"]["examples"]
    examples = [quantum_control(sample) for sample in samples if sample["prime"]]
    assert len(examples) == 6
    return dict(quantum=examples, classical=classical_control(), benchmark=costs())


if __name__ == "__main__":
    result = run()
    assert result == json.loads((HERE / "readout_root.json").read_bytes())
    print(sum(row["p"] for row in result["quantum"]), "frequency checks")
    print(result["classical"])
    print(result["benchmark"])
