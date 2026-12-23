"""Small exact adversarial replay of the paired Jacobi-root score on Proth inputs."""

from collections import Counter
from itertools import product
from math import gcd, prod


def factor(n):
    factors = {}
    q = 2
    while q*q <= n:
        while n % q == 0:
            factors[q] = factors.get(q, 0) + 1
            n //= q
        q += 1
    if n > 1:
        factors[n] = 1
    return factors


def legendre(unit, q):
    assert unit % q
    return 1 if pow(unit, (q-1)//2, q) == 1 else -1


def small_twist_sign(n, s):
    """For the real game s is 1 or a prime unit. Only small remainders enter."""
    assert n % 4 == 1
    return 1 if s == 1 else legendre(n, s)


def trial(n, h, t, w, s, predictor):
    """Caller supplies fresh uniform units t,w and a prime unit twist or 1."""
    right = (s*t*w*w) % n
    z = pow(t, 1 << h, n)
    other = pow(right, 1 << h, n)
    return predictor(z) * predictor(other) * small_twist_sign(n, s)


def replay(n, h):
    assert n % 12 == 5 and (n-1) % (2 << h) == 0
    factors = factor(n)
    primes = list(factors)
    modulus = 2 << h
    units = [t for t in range(1, n) if gcd(t, n) == 1]
    support = sum(1 << i for i, q in enumerate(primes) if factors[q] % 2)
    visible = sum(1 << i for i, q in enumerate(primes) if q % modulus == 1)
    assert support != 0
    characters = []
    for mask in range(1 << len(primes)):
        local = [q for i, q in enumerate(primes) if mask & (1 << i)]
        characters.append({t: prod(legendre(t, q) for q in local) for t in units})
    jacobi = characters[support]
    labels = {t: pow(t, 1 << h, n) for t in units}
    alphabet = sorted(set(labels.values()))
    index = {z: i for i, z in enumerate(alphabet)}
    address = {t: index[labels[t]] for t in units}

    # Test every quadratic character for constancy on each label fiber.
    witnesses = []
    for mask, psi in enumerate(characters):
        lookup = {labels[t]: psi[t] for t in units}
        descends = all(lookup[labels[t]] == psi[t] for t in units)
        assert descends == (mask & ~visible == 0)
        if descends:
            witnesses.append(tuple(lookup[z] for z in alphabet))
    if len(factors) == 1 and n == primes[0]:
        exponent = (n - 1) // modulus
        assert all(pow(labels[t], exponent, n) == jacobi[t] % n for t in units)

    # Uniform over one representative of each local sign pattern. This small
    # control uses the factorization and has exactly zero nontrivial bias.
    reps = {tuple(legendre(t, q) for q in primes): t for t in units}
    assert len(reps) == len(characters)
    six_bits = [s for s in (37, 41, 43, 47, 53, 59, 61) if n % s]
    for s in [1, 3] + six_bits:
        assert small_twist_sign(n, s) == jacobi[s % n]
    assert jacobi[3] == -1
    twists = ((1, 3), tuple(reps.values()), tuple(six_bits))
    matrices, eigenvalues = [], []
    for choices in twists:
        # Direct count by observed labels. Group identical multipliers only.
        signed = Counter()
        for s in choices:
            for w in units:
                signed[s*w*w % n] += jacobi[s % n]
        reduced = Counter()
        for t in units:
            for multiplier, count in signed.items():
                if count:
                    reduced[address[t], address[t*multiplier % n]] += count
        matrices.append([(a, b, v) for (a,b), v in reduced.items() if v])
        eigenvalues.append([
            sum(psi[s % n] * jacobi[s % n] for s in choices)
            for psi in characters
        ])

    truth_visible = support & ~visible == 0
    tiny_survives = any(q % modulus == 1 and q % 3 == 2 for q in primes)
    expected = [int(tiny_survives), int(truth_visible)]
    best = [0, 0]
    size = len(alphabet)
    if size <= 12:
        tables = product((-1, 1), repeat=size)
    else:
        tables = witnesses + [tuple(1 if (z*z+3) % 7 < 3 else -1 for z in alphabet)]
    count = 0
    for values in tables:
        count += 1
        fourier = [
            sum(values[address[t]] * psi[t] for t in units)
            for psi in characters
        ]
        for j, choices in enumerate(twists):
            direct = sum(v * values[a] * values[b] for a,b,v in matrices[j])
            spectral = sum(v*c*c for v,c in zip(eigenvalues[j], fourier))
            assert direct == spectral
            if j < 2:
                best[j] = max(best[j], direct)
            else:
                bias = max(abs(v) for mask,v in enumerate(eigenvalues[j]) if mask != support)
                assert abs(direct - len(choices)*fourier[support]**2) <= bias*len(units)**2
    for j, value in enumerate(expected):
        assert best[j] == value * len(twists[j]) * len(units)**2

    # Exercise the actual two-call scorer independently of the grouped count.
    arbitrary = tuple(1 if z % 5 < 2 else -1 for z in alphabet)
    predict = dict(zip(alphabet, arbitrary)).__getitem__
    observed = sum(trial(n, h, t, w, s, predict)
                   for t in units[:12] for w in units for s in (1,3))
    explicit = sum(jacobi[s] * arbitrary[address[t]] * arbitrary[address[t*s*w*w % n]]
                   for t in units[:12] for w in units for s in (1,3))
    assert observed == explicit
    print(f"n={n:3d} h={h} labels={size:3d} tables={count:4d} "
          f"max tiny={expected[0]} balanced={expected[1]}")
    return count


def divisor_check():
    tests = 0
    for n in range(5, 10000, 12):
        for q in factor(n):
            if q == n:
                continue
            base = 4
            while (n - 1) % (base*base) == 0:
                if q % base == 1:
                    assert n >= base**3 + 1
                    tests += 1
                base *= 2
    assert tests and 65 == 4**3 + 1
    exponent = 332_192_752
    largest = 5**24 * (1 + 6*((1 << 27) - 1))
    bits = largest.bit_length()
    assert bits == 86 and exponent % 3 and exponent % 2 == 0
    assert (1 + pow(5,24,12)*pow(2,exponent,12)) % 12 == 5
    assert exponent + bits < 332_192_839
    easy = 110_730_946
    assert 2 * easy <= exponent and 3 * easy >= exponent + bits
    power, length = 83_078_096, 695
    excess = 4 * power - exponent
    assert 0 <= excess <= power
    assert excess >= 6 + (2*length+1)*bits
    assert length*(excess-1-2*bits) >= exponent-3*power+bits+2
    print(f"{tests} divisor checks, complete depths {easy-1:,} and {power-1:,}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    games = ((5,1), (17,1), (17,2), (17,3), (65,1), (65,2),
             (77,1), (161,1), (245,1), (377,1), (377,2), (665,1))
    checked = sum(replay(n,h) for n,h in games)
    print(f"{checked} predictor tables, {3*checked} direct/spectral comparisons")
    divisor_check()
