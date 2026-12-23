"""Sparse direct Fourier controls for extraction from selective root bins."""

from collections import defaultdict
from fractions import Fraction
from math import cos, isqrt, pi, sin
from time import perf_counter


def target(bins):
    # p > 2^200, H=2^96. The two-arc Fourier tail is < 2^-39.
    assert Fraction(4*bins, 2**400)+Fraction(2*bins, 2**96) < Fraction(1, 2**78)
    coverage, precision = Fraction(1, 100), Fraction(19, 20)
    error = Fraction(1, 2**39)
    overlap = coverage*(precision-Fraction(1, bins))-error
    full = overlap**2/Fraction(bins-1, bins)
    phase = (coverage*(2*precision-1)-error)**2
    assert full > Fraction(8986, 10**8)
    assert phase > Fraction(8099, 10**8)
    return float(full), float(phase)


def control(bins, root):
    p = 3967
    assert all(p % i for i in range(2, isqrt(p)+1))
    # All 20 answered square labels lie near a zero of the first cosine.
    # Give the most distant one a deliberately wrong, opposite-half label.
    centers = sorted(range(1, (p+1)//2), key=lambda t: abs(p-4*t))[:20]
    table = {t*t % p: 2*bins*t//p for t in centers}
    table[centers[-1]**2 % p] ^= bins//2
    z = root*root % p
    active = []
    correct = 0
    for u in range(p):
        answer = table.get(z*u*u % p)
        if answer is None:
            continue
        t = u*root % p
        correct += int(answer == 2*bins*min(t, p-t)//p)
        active.append((u, answer))
    assert correct == 38 and len(active) == 40
    wave = [complex(cos(2*pi*j/p), -sin(2*pi*j/p))/p for j in range(p)]
    full = phase = total = total_phase = 0.0
    frequencies = set()
    inverse = pow(z, -1, p)
    for frequency in range(p):
        amplitudes = defaultdict(complex)
        signed = 0j
        for u, answer in active:
            value = wave[frequency*u % p]
            amplitudes[answer] += value
            signed += value if answer < bins//2 else -value
        mass = sum(abs(a)**2 for a in amplitudes.values())
        total += mass
        total_phase += abs(signed)**2
        square = frequency**2*inverse % p
        d = isqrt(square)
        if d and d*d == square:
            candidate = frequency*pow(d, -1, p) % p
            assert candidate*candidate % p == z
            frequencies.add(frequency)
            full += mass
            phase += abs(signed)**2
    expected = {root*k % p for k in range(-isqrt(p-1), isqrt(p-1)+1) if k}
    assert frequencies == expected
    assert abs(total-40/p) < 1e-12 and abs(total_phase-40/p) < 1e-12
    return full, phase


def main():
    if not __debug__:
        raise SystemExit("enable assertions")
    start = perf_counter()
    for bins in (256, 65536):
        first = control(bins, 37)
        second = control(bins, 941)
        assert all(abs(a-b) < 1e-12 for a, b in zip(first, second, strict=True))
        print(bins, "small control", first, "target lower bounds", target(bins))
    print(f"Replay: {perf_counter()-start:.3f} s")


if __name__ == "__main__":
    main()
