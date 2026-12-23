"""Bound the bias of a uniform prime twist under GRH and replay the CRT game."""

from fractions import Fraction
from math import gcd, prod


N_BITS = 332_192_839


def conditional_bound(bits):
    """Grenié and Molteni, Corollary 1.4, with the negative terms dropped."""
    assert bits % 2 == 0
    x = 1 << bits
    root = 1 << (bits // 2)
    lower = Fraction(69 * bits, 100)
    upper = Fraction(7 * bits, 10)
    log_discriminant = Fraction(7 * N_BITS, 10)
    a = Fraction(1, 6) + Fraction(58, 10) / lower
    b = Fraction(1, 24) + 3 / lower
    c = Fraction(3, 10) + Fraction(133, 10) / lower
    rational_error = root * (b * upper + c)
    quadratic_error = root * (a * log_discriminant + 2 * b * upper + c)
    numerator = rational_error + quadratic_error + root + N_BITS
    denominator = x / (2 * upper) - rational_error - N_BITS
    assert denominator > 0
    return numerator / denominator


def legendre(t, p):
    return 1 if pow(t, (p - 1) // 2, p) == 1 else -1


def local_answer(total, square, p):
    """Read the unordered pair modulo one prime from the two public labels."""
    r = next(i for i in range(p) if i * i % p == square % p)
    inverse = (p + 1) // 2
    a = (total + r) * inverse % p
    b = (total - r) * inverse % p
    assert a and b
    return (legendre(a, p) + legendre(b, p)) // 2


def check_blinded(n, units, characters, jacobi, active):
    """Maximize the score independently for every observed (d, X, Z)."""
    primes = [b for b in (37, 41, 43, 47, 53, 59, 61) if gcd(b, n) == 1]
    bias = max(abs(sum(psi[b % n] for b in primes)) for psi in characters[1:])
    hits = 0
    for b in primes:
        d = jacobi[b % n] * b
        all_plus = all(legendre(d, q) == 1 for q in active)
        hits += int(all_plus)
        totals = {}
        for t in units:
            for u in units:
                labels = (u * (t * t + d) % n, u * t % n)
                totals[labels] = totals.get(labels, 0) + jacobi[t]
        optimum = sum(abs(value) for value in totals.values())
        assert optimum == len(units) ** 2 * int(all_plus)
    scale = 1 << (len(active) - 1)
    assert abs(hits * scale - len(primes)) <= (scale - 1) * bias
    return Fraction(hits, len(primes))


def check_game(factors):
    n = prod(p**e for p, e in factors)
    assert n % 8 == 7
    units = [t for t in range(1, n) if gcd(t, n) == 1]
    twists = [s for s in (2, 3, 5, 7, 11, 13, 17) if gcd(s, n) == 1]
    characters = []
    for mask in range(1 << len(factors)):
        support = [p for i, (p, _) in enumerate(factors) if mask & (1 << i)]
        characters.append({t: prod(legendre(t, p) for p in support) for t in units})
    active = [p for p, e in factors if e % 2]
    jacobi = characters[sum((e % 2) << i for i, (_, e) in enumerate(factors))]
    blinded = check_blinded(n, units, characters, jacobi, active)

    def optimal(total, square):
        return prod(local_answer(total, square, p) for p in active)

    def arbitrary(total, square):
        return (5 * total**2 + 7 * square + total * square) % 3 - 1

    size = len(units)
    for predictor in (optimal, arbitrary):
        row = {
            t: sum(predictor((t + u) % n, (t - u) ** 2 % n) for u in units)
            for t in units
        }
        direct = 0
        for s in twists:
            for sign in (-1, 1):
                weight = jacobi[sign * s % n]
                for w in units:
                    multiplier = sign * s * w * w % n
                    direct += weight * sum(row[t] * row[multiplier * t % n] for t in units)
        spectral = 0
        for mask, character in enumerate(characters):
            coefficient = sum(row[t] * character[t] for t in units)
            assert abs(coefficient) * (1 << mask.bit_count()) <= size**2
            if character[n - 1] == -1:
                bias = sum(jacobi[s % n] * character[s % n] for s in twists)
                spectral += coefficient**2 * bias
        assert direct == 2 * spectral
        if predictor is optimal:
            score = Fraction(spectral, len(twists) * size**4)
            assert score == Fraction(1, 4 ** len(active))
            print(f"n={n}, support={len(active)}, blinded={blinded}, alternate={score}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    # ln 2 = 2 atanh(1/3). After the first two terms, use a geometric tail.
    first = 2 * (Fraction(1, 3) + Fraction(1, 81))
    tail = 2 * Fraction(1, 5 * 3**5) / (1 - Fraction(1, 9))
    assert Fraction(69, 100) < first < first + tail < Fraction(7, 10)
    for bits, exponent in ((80, 7), (96, 15), (128, 30), (256, 94)):
        bound = conditional_bound(bits)
        assert bound < Fraction(1, 1 << exponent)
        print(f"{bits} bits, conditional bias <= {float(bound):.7g} < 2^-{exponent}")
    for factors in (
        [(7, 1)],
        [(3, 1), (5, 1)],
        [(3, 2), (7, 1)],
        [(5, 2), (7, 1)],
        [(3, 1), (5, 1), (17, 1)],
    ):
        check_game(factors)
