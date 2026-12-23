"""Check signed regrouping bounds and try transporting square-chain checkpoints."""

from fractions import Fraction
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

M = 332_192_807
SURVIVORS = 4_788_331
COUNT = 512
STRIDES = (1, 2, 4, 8)


def check_constants():
    # Log height bound after evaluating a cubic ratio at -1/2^m.
    width = 4 * M + 29
    assert 9 * width + 9 < 37 * M
    assert 3 * width + 3 < 13 * M
    # Integer checks for the small rational endpoint cutoff, without giant powers.
    assert 14**4 > 2**15 and 15 * (1 << 28) > 3 * width + 4
    assert 9 > 2**3 and 3 * (1 << 31) > 3 * width + 4
    for r in (1, 2):
        possible = set()
        for a in range(1, 14):
            for b in range(1, 14):
                w = Fraction(3**r * a**3, b**3)
                if max(w.numerator, w.denominator) <= 13:
                    possible.add(w)
        first = {Fraction(3), Fraction(3, 8), Fraction(1, 9), Fraction(8, 9)}
        assert possible == (first if r == 1 else {1 / w for w in first})
    # Every label needs either an inexact three-step edge or a small endpoint.
    slots = 0
    while 2 * slots**2 + 48 * slots < SURVIVORS:
        slots += 1
    updates = M - 2  # indices 1 through M-2, excluding the initial input
    windows = updates // 33
    ratio = SURVIVORS * (M - 1) / (slots * windows)
    assert slots == 1536 and ratio < 102_875
    print("window slots, complete windows, maximum ordinary ratio", slots, windows, ratio)
    for signed in (False, True):
        # Canonical or balanced numerical squares, with no rational change of basis.
        multiplicity = 2 if signed else 1
        needed = isqrt(4 * SURVIVORS // multiplicity)
        if needed**2 * multiplicity < 4 * SURVIVORS:
            needed += 1
        print(
            "balanced",
            signed,
            "window slots",
            needed,
            "ratio",
            SURVIVORS * (M - 1) / (needed * ((M - 1) // 30)),
        )


def panel(m):
    """The first 512 screened k, with the sieve covering differences of t."""
    assert m % 2 and m >= 31
    limit = 4096
    mask = bytearray(limit)
    for p in range(5, limit):
        if not fmpz(p).is_prime():
            continue
        start = (-2 - pow(2, -m, p)) * pow(3, -1, p) % p
        for t in range(start, limit, p):
            mask[t] = 1
    values = [2 + 3 * t for t in range(limit) if not mask[t]][:COUNT]
    assert len(values) == COUNT
    return values


def replay(m, multipliers):
    moduli = [1 + (k << m) for k in multipliers]
    primes = [bool(fmpz(n).is_prime()) for n in moduli]
    x = [3] * len(moduli)
    y = [1] * len(moduli)
    shared_prefix = True
    late_inputs = 0
    late_duplicates = 0
    r = 1
    for _ in range(m - 1):
        if not shared_prefix:
            late_inputs += len(x)
            late_duplicates += len(x) - len(set(x))
        shared_prefix = shared_prefix and min(x) ** 2 < max(moduli)
        b, r = divmod(2 * r, 3)
        for j, n in enumerate(moduli):
            x[j] = x[j] ** 2 % n
            y[j] = 3**b * y[j] ** 2 % n
            assert 3**r * y[j] ** 3 % n == x[j]
    for k, n, v, prime in zip(multipliers, moduli, x, primes, strict=True):
        assert pow(3, 1 << (m - 1), n) == v
        assert (pow(v, k, n) == n - 1) == prime
    print(
        "m, prime count, after first all-reducing layer, duplicates",
        m,
        sum(primes),
        late_inputs,
        late_duplicates,
    )
    return moduli, primes


def transfer(m, depth, multipliers, moduli, primes):
    """Try both neighbors at four distances and two quotient corrections."""
    s = m - depth
    assert 1 << (2 * s) > max(moduli)
    unit = 1 << (depth + 2)
    assert unit <= 1 << m
    residues = [pow(3, 1 << depth, n) for n in moduli]
    low = [(1 - x) % unit for x in residues]
    common = pow(3, 1 << depth, 1 << m)
    full = [(common - x) % (1 << m) for x in residues]
    assert all(a == b % unit for a, b in zip(low, full, strict=True))
    exact = [0, 0, 0]
    passes = [0, 0, 0]
    total = 0
    prime_trials = 0
    early = 0
    for j, (k, n, prime) in enumerate(zip(multipliers, moduli, primes, strict=True)):
        exponent = k << (s - 1)
        assert (pow(residues[j], exponent, n) == n - 1) == prime
        for step in STRIDES:
            for i in (j - step, j + step):
                if not 0 <= i < len(moduli):
                    continue
                source = moduli[i]
                assert gcd(source, n) == 1
                # Independent check of the omitted quotient modulo the target.
                q = pow(3, 1 << depth, source * n) // source
                assert (residues[i] + q * source) % n == residues[j]
                estimates = (0, low[i], full[i])
                guesses = [(residues[i] + estimate * (source - n)) % n for estimate in estimates]
                if depth <= 8:
                    actual = 3 ** (1 << depth) // source
                    early += 0 < actual < unit
                    if actual < unit:
                        assert guesses[1] == residues[j]
                for t, value in enumerate(guesses):
                    assert (value == residues[j]) == (q == estimates[t])
                    exact[t] += value == residues[j]
                    passed = pow(value, exponent, n) == n - 1
                    assert not passed or prime
                    passes[t] += passed
                total += 1
                prime_trials += prime
    print(
        "m, depth, pairs, prime targets, exact, passes, short positive quotients",
        m,
        depth,
        total,
        prime_trials,
        exact,
        passes,
        early,
    )


def main():
    start = process_time()
    ctx.threads = 1
    check_constants()
    for m in (39, 31, 63, 127, 255):
        ks = panel(m)
        moduli, primes = replay(m, ks)
        if m == 255:
            transfer(m, 8, ks, moduli, primes)
        depth = 5 if m == 39 else m - ((m + 14) // 2 + 1)
        transfer(m, depth, ks, moduli, primes)
    print("CPU seconds", process_time() - start)


if __name__ == "__main__":
    main()
