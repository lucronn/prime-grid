"""Check the unit-frequency law, Fourier shells and circular-window bound."""

from cmath import exp, pi
from collections import Counter
from fractions import Fraction
from math import gcd, prod, sqrt

from proth_twist import factor
from proth_unit import jacobi


def constants():
    low, high = 332_192_807, 332_192_839
    count = high // 30
    intervals_log = 300_000_088
    root = 1 << 15
    coefficient = 2 * (1 + Fraction(1, root)) / (1 - Fraction(2, root**2))
    assert coefficient < Fraction(2001, 1000)
    assert 1 + coefficient**2 < Fraction(501, 100)
    assert Fraction(501, 100)**3 < 128
    assert high < 2**29 and high - 332_192_752 == 87
    assert 2*count * 1000 < 21 * 2**30
    margin = (low - intervals_log - Fraction(7*count, 3)) / 2 - 30
    assert margin > 3_177_700
    return margin


def phases(n):
    return [exp(2j * pi * x / n) for x in range(n)]


def measured(n):
    """Direct two-register amplitudes with neither probability nor CRT shortcuts."""
    roots = phases(n)
    state = [(x, pow(x, -1, n), jacobi(x, n)) for x in range(1, n) if gcd(x, n) == 1]
    units = [x for x, _, _ in state]
    mass = [0.0] * n
    rows = []
    for a in units:
        row = {}
        for b in units:
            amplitude = sum(sign * roots[(a*x + b*y) % n] for x, y, sign in state)
            t = a*b % n
            row[t] = abs(amplitude)**2 / n
            mass[t] += row[t]
        rows.append(row)
    square_sums = [0j] * n
    for x in units:
        square_sums[x*x % n] += roots[2*x % n]
    for row in rows:
        for t, value in row.items():
            assert abs(value - abs(square_sums[t])**2) < 1e-9
    total = sum(mass)
    return [w/total for w in mass], len(units)**2


def local_transform(q, e, multiplier):
    """Independent CRT law and conductor-specific coefficient bounds."""
    modulus = q**e
    roots = phases(modulus)
    units = [x for x in range(modulus) if x % q]
    denom = len(units) - int(e == 1)
    transform = []
    for s in range(modulus):
        coeff = sum(roots[(s*x*x) % modulus] * (1 + roots[4*multiplier*x % modulus])
                    for x in units) / denom
        if s == 0:
            assert abs(coeff - 1) < 1e-10
        elif e == 1:
            assert abs(coeff) <= 2 * (sqrt(q) + 1) / (q - 2) + 1e-10
        elif s % q:
            assert abs(abs(coeff) - sqrt(modulus) / denom) < 1e-10
        elif s % (modulus // q) == 0:
            assert abs(coeff) <= (sqrt(q) + 1) / (q-1) + 1e-10
        else:
            assert abs(coeff) < 1e-10
        transform.append(coeff)
    return transform


def check_spectrum(n, mass):
    roots = phases(n)
    local = []
    for q, e in factor(n).items():
        modulus = q**e
        multiplier = pow(n // modulus, -1, modulus)
        local.append((multiplier, local_transform(q, e, multiplier)))
    for s in range(n):
        direct = sum(w * roots[s*t % n] for t, w in enumerate(mass))
        crt = prod(table[s*k % len(table)] for k, table in local)
        assert abs(direct - crt) < 1e-9


def check_shells(mask, roots):
    """Verify the indicator estimate on each signed dyadic block."""
    n = len(mask)
    jumps = sum(value != mask[i-1] for i, value in enumerate(mask))
    shell = 1
    while shell <= n//2:
        shift = max(1, n // (4*shell))
        energy = 0.0
        for s in range(shell, min(2*shell, n//2 + 1)):
            assert n <= 8*s*shift <= 4*n
            coeff = sum(roots[s*i % n] for i, flag in enumerate(mask) if flag) / n
            energy += 2 * abs(coeff)**2
        assert energy <= jumps / shell + 1e-10
        shell *= 2


def check_windows(n, mass):
    length = n.bit_length()
    m = ((n-1) & -(n-1)).bit_length() - 1
    roots = phases(n)
    tests = Counter()
    for width in range(1, length+1):
        for start in range(length):
            end = start + width
            if end <= m:
                multiplier = 1 << end
                cap = 1 << width
                tests["low"] += 1
            elif end <= length:
                multiplier = 1
                cap = 1 << (length - start)
                tests["high"] += 1
            else:
                multiplier = 1 << (end - length)
                cap = (1 << width) + multiplier
                tests["wrap"] += 1
            bins = []
            residual = Counter()
            for index in range(n):
                t = index * multiplier % n
                window = ((t | (t << length)) >> start) % (1 << width)
                bins.append(window)
                residual[window] += mass[t] - 1/n
            assert sum(bins[i] != bins[i-1] for i in range(n)) <= cap
            # The union maximizing positive discrepancy for this particular law.
            check_shells([residual[label] > 0 for label in bins], roots)
    return tests


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    print("target margin in bits", constants())
    cases = (9, 15, 17, 25, 27, 35, 41, 45, 49, 65, 81, 85)
    entries = frequencies = 0
    total = Counter()
    for n in cases:
        mass, count = measured(n)
        check_spectrum(n, mass)
        total.update(check_windows(n, mass))
        entries += count
        frequencies += n
    print("inputs, unit pairs, spectrum values", len(cases), entries, frequencies)
    print("circular windows", total.total(), dict(total))
    masks = 0
    for n in (3, 5, 7, 9):
        roots = phases(n)
        for subset in range(1 << n):
            check_shells([(subset >> i) & 1 for i in range(n)], roots)
            masks += 1
    print("all-mask checks", masks)
