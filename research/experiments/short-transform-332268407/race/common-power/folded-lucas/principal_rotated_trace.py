"""Exact shifted fractions, Lucas jumps, and the cost of a sequence of short outputs."""

import json
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path

from flint import fmpz


def bits(a):
    return abs(a).bit_length()


def value(triple, p):
    a, u, v = triple
    modulus = (1 << p) - 1
    return (u << (a % p)) * pow(v, -1, modulus) % modulus


def width(triple):
    _, u, v = triple
    return bits(u) + bits(v)


def fractions(x, p):
    """Euclidean convergents for each rotation of x / (2^p-1)."""
    modulus = (1 << p) - 1
    for a in range(p):
        previous, u = modulus, x
        last_v, v = 0, 1
        while u:
            if u & v & 1 and gcd(u, v) == 1:
                yield a, (u if v > 0 else -u), abs(v)
            q, r = divmod(previous, u)
            previous, u = u, r
            last_v, v = v, last_v - q * v
        x = (x >> 1) | ((x & 1) << (p - 1))


def shortest(x, p):
    triple = min(fractions(x, p), key=width)
    assert value(triple, p) == x and width(triple) < p
    return triple


def brute(x, p):
    """Independent search over denominators and rotations."""
    modulus = (1 << p) - 1
    best = p
    for v in range(1, 1 << (p - 2), 2):
        if gcd(v, modulus) > 1 or bits(v) + 1 >= best:
            continue
        y = x * v % modulus
        for _ in range(p):
            u = y if y & 1 else modulus - y
            if gcd(u, v) == 1:
                best = min(best, bits(u) + bits(v))
            y = 2 * y % modulus
    return best


def edge(left, right, p):
    """Lift a modular edge after rotating its three integer terms as a group."""
    a, u, v = left
    b, w, z = right
    coefficients = (u * u * z, -v * v * w, -v * v * z)
    starts = (2 * a % p, b, 1)
    mask = (1 << p) - 1
    if sum(map(bits, coefficients)) >= p:
        return None
    occupied = 0
    for coefficient, start in zip(coefficients, starts):
        interval = ((1 << bits(coefficient)) - 1) << start
        occupied |= (interval & mask) | (interval >> p)
    cut = (mask ^ occupied).bit_length() - 1
    assert cut >= 0
    exponents = [(s - cut - 1) % p for s in starts]
    assert sum(c << i for c, i in zip(coefficients, exponents)) == 0
    d, e = (exponents[i] - exponents[2] for i in range(2))
    assert z == v * v
    assert (d - 2 * a + 1) % p == (e - b + 1) % p == 0
    assert max(abs(d), abs(e)) <= max(2 * bits(u), bits(w), 2 * bits(v)) + 1
    return d, e


def lift_run(triples, p):
    """Return exact rational suffix for a block below the total width bound."""
    total = sum(map(width, triples))
    assert 4 * total + 3 < p
    previous = None
    suffix = []
    for left, right in zip(triples, triples[1:]):
        d, e = edge(left, right, p)
        if previous is not None:
            assert d == 2 * previous + 1
        previous = e
        _, u, v = right
        x = Fraction(2) ** (e + 1) * u / v
        if suffix:
            assert x == suffix[-1] ** 2 - 2
        assert x.numerator * pow(x.denominator, -1, (1 << p) - 1) % ((1 << p) - 1) == value(right, p)
        suffix.append(x)
    return suffix


def rational_controls():
    checks = 0
    for p in (5, 7, 9, 11):
        for x in range(1, (1 << p) - 1):
            assert width(shortest(x, p)) == brute(x, p)
            checks += 1
    print("Exhaustive minimum-width controls", checks)
    p = 521
    count = edges = 0
    for a, u, v in product(range(-4, 5), range(-13, 14, 2), range(1, 10, 2)):
        if gcd(u, v) != 1:
            continue
        x = Fraction(2) ** a * u / v
        if x.denominator == 1 and abs(x) <= 2:
            continue
        block = []
        expected = []
        total = 0
        while True:
            numerator = x.numerator
            v = x.denominator
            low = (abs(numerator) & -abs(numerator)).bit_length() - 1
            denominator_low = (v & -v).bit_length() - 1
            triple = (low - denominator_low) % p, numerator >> low, v >> denominator_low
            total += width(triple)
            if 4 * total + 3 >= p:
                break
            block.append(triple)
            expected.append(x)
            x = x * x - 2
        assert lift_run(block, p) == expected[1:]
        count += 1
        edges += len(block) - 1
    print("Rational orbits, lifted edges", count, edges)


def cyclic_width(x, p):
    """Discard the longest run of zeros or ones, including across the boundary."""
    mask = (1 << p) - 1
    if not x:
        return 0
    longest = 0
    for y in (x, mask ^ x):
        z = y | y << p
        run = 0
        while z:
            z &= z >> 1
            run += 1
        longest = max(longest, run)
    return p - longest


def trajectories():
    prime_exponents = {13, 17, 19, 31, 61, 89, 107, 127, 521, 607, 1279, 2203}
    samples = Counter()
    for p in sorted(prime_exponents | {11, 23, 29, 37, 43, 53, 73, 97, 103, 109, 113}):
        modulus = (1 << p) - 1
        trace = 4
        x, y = fmpz(2), fmpz(1)
        minimum = 2 * p
        projections = []
        signed = []
        for j in range(p - 2):
            assert 2 * x % modulus == trace
            assert (x * x - 3 * y * y) % modulus == 1
            if trace in (0, 1, 2, modulus - 1, modulus - 2):
                assert p not in prime_exponents
                break
            if p <= 127:
                word = shortest(trace, p)
                projections.append(word)
                signed.append(cyclic_width(trace, p) + 1)
                if len(projections) >= 2:
                    lifted = edge(projections[-2], projections[-1], p)
                    samples["integer lifts"] += int(lifted is not None)
                samples["fraction states"] += 1
            if p in prime_exponents and 1 << j >= (p + 1) // 2:
                size = cyclic_width(int(x), p) + cyclic_width(int(y), p)
                assert 2 * size + 3 >= p
                minimum = min(size, minimum)
                samples["Pell pairs"] += 1
            trace = (trace * trace - 2) % modulus
            x, y = (2 * x * x - 1) % modulus, 2 * x * y % modulus
        else:
            assert (trace == 0) == (p in prime_exponents)
        if projections:
            weights = list(map(width, projections))
            assert all(a <= b for a, b in zip(weights, signed))
            # Check every block below the aggregate bound against a rational orbit.
            for i in range(len(weights)):
                total = 0
                for j in range(i, len(weights)):
                    total += weights[j]
                    if 4 * total + 3 >= p:
                        break
                    if j >= i + 2:
                        lift_run(projections[i:j+1], p)
                        samples["exact short runs"] += 1
            if p >= 89:
                print("p", p, "prime" if p in prime_exponents else "composite",
                      "mean shifted fraction and integer widths",
                      round(sum(weights) / len(weights), 2), round(sum(signed) / len(signed), 2))
        elif p in prime_exponents:
            print("p", p, "minimum combined shifted width", minimum)
    print(dict(samples))


def power_controls():
    lifted = forced = contiguous = 0
    for p in (23, 29, 31, 37, 43, 61, 89, 107, 127):
        modulus = (1 << p) - 1
        for seed in (3, 5, 7):
            t = seed
            words = []
            for _ in range(p - 1):
                if t == 0:
                    break
                triple = shortest(t, p)
                if width(triple) == 2:
                    break
                words.append(triple)
                t = t * t % modulus
            length = (p // 3).bit_length() + 1
            assert 3 * 2**(length - 1) > p
            for i, (a, u, v) in enumerate(words):
                for jump in (1, 2, 3, 4):
                    if i + jump >= len(words):
                        continue
                    target = words[i + jump]
                    exponent = 1 << jump
                    if exponent * width(words[i]) + width(target) < p:
                        assert target == (exponent * a % p, u**exponent, v**exponent)
                        lifted += 1
                    else:
                        forced += 1
                if i + length <= len(words):
                    assert 2 * sum(map(width, words[i:i+length])) >= p
                    contiguous += 1
    print("Power jumps lifted, outside guarantee, block checks", lifted, forced, contiguous)


def prize_budget():
    source = Path(__file__).resolve().parents[2] / "broad-screen/cuda/summary.json"
    report = json.loads(source.read_text())
    budget = report["one_year_seconds_per_input"]
    for p in (332_268_407, 337_223_773):
        lower = (p - 4) // 4 + 1
        assert 4 * (lower - 1) + 3 < p <= 4 * lower + 3
        assert (1 << 28) > lower and (1 << 27) > lower + 2
        assert sum(1 << j for j in (26, 24, 22)) > lower
        # (2 + sqrt(3))^4 > 2^7. Compare the logarithms after multiplying by 4.
        j = 0
        while 7 * (1 << j) <= 2 * (p + 1):
            j += 1
        min_pair = (p - 3) // 2
        traffic = ((p - 2) // 29) * lower / 4
        assert 3 * 2**27 > p
        power_traffic = ((p - 2) // 28) * ((p + 1) // 2) / 4
        print("p", p, "power block bits", (p + 1) // 2,
              "multiple of budget", round(power_traffic / 320e9 / budget, 3))
        print("p", p, "Pell threshold", j, "pair bits", min_pair, "block bits", lower,
              "bytes", int(traffic), "multiple of budget", round(traffic / 320e9 / budget, 3))


if __name__ == "__main__":
    rational_controls()
    trajectories()
    power_controls()
    prize_budget()
