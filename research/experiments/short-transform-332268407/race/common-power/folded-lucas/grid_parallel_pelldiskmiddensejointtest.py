"""Cost of carrying randomized Proth powers by one polynomial per step."""

from fractions import Fraction
from math import gcd, lcm, prod
from random import Random

from flint import ctx, fmpz, fmpz_poly

from grid_parallel_pelldiskmiddense import SIZE, Q
from grid_subset_relations import initial
from suffix import schedule

COUNT = 15_202_085
BATCH = 9_156_169
SIEVE = 71_582_789
WRITES = 320 * 10**9 * 8 * 365 * 86400


def odd_orders(degree):
    # phi(n)^2 >= n/2 by multiplication over prime powers.
    end = 2 * degree**2
    phi = list(range(end + 1))
    for p in range(2, end + 1):
        if phi[p] == p:
            for t in range(p, end + 1, p):
                phi[t] -= phi[t] // p
    assert end < SIEVE
    return sum(v for v in phi[1::2] if v <= degree)


def budget(degree, bits, limit, prob, loss, multiplicity, prime, height_bits):
    assert Q == 332_192_812 and SIZE == 2**27 and 30 * SIZE < 2**32
    assert 2 * SIEVE > SIZE and SIEVE**2 > SIZE
    assert (Q // limit + 1) * bits + 34 < limit
    assert [a for a in range(1, 32, 2) if Q % a == 0] == [1, 7]
    exceptions = 2**bits // 30 + 1000
    assert exceptions > 2**bits // 30 + 1 + 2**5
    small = 2 ** (bits - 1) * (limit * (limit + 1) // 2 + bits * limit)
    weight = (Q + 32) * COUNT
    theta = Fraction(prob, 1000)
    cap = Fraction(loss, 100)
    orders = odd_orders(degree)
    assert Fraction(orders, 2**bits) + Fraction(2, SIEVE) < theta
    fourth = theta / COUNT**3 + 3 * theta**2 / COUNT**2 + Fraction(1, 2**128)
    error = fourth / (cap - theta) ** 4
    assert error < Fraction(2, 10**9)
    mass = (
        BATCH * Q
        - 27 * SIZE
        - multiplicity * small
        - exceptions * (Q + 32)
        - cap * weight
    )
    assert fmpz(prime).is_prime() and prime > degree**2
    exponent_floor = (prime // (2 * degree)).bit_length() - 1
    assert exponent_floor * 2**height_bits > (prime + 1) * (2 * degree - 1)
    window = 49 + height_bits
    overhead = (window - 1) * (degree**2 + 15 * degree)
    minimum = (mass - overhead) / (3 * degree + 1)
    assert minimum + 5 < 2**48
    years = (Q // window) * minimum / WRITES
    print(
        "D, odd count, error, mass, W", degree, orders, float(error), int(mass), window
    )
    print(
        "Bits per window, years largest, dense",
        int(minimum),
        float(years),
        float((degree + 1) * years),
    )


def square_roots(relation, modulus):
    """Send each root z to z², preserving multiplicities."""
    values = relation.coeffs()
    even, odd = fmpz_poly(values[::2]), fmpz_poly(values[1::2])
    return (even**2 - fmpz_poly([0, 1]) * odd**2) % modulus


def exact_suffix(relation, point, depth, modulus, values):
    x = fmpz_poly([0, 1])
    assert gcd(int(relation.content()), modulus) == 1
    for _ in range(depth):
        relation = square_roots(relation, modulus)
        point = point**2 % modulus
        assert relation(point) % modulus == 0
    for k, n in values.items():
        result = relation.resultant(x**k + 1)
        assert (result % n == 0) == bool(fmpz(n).is_prime())


def pooled_suffix(point, depth, modulus, values):
    """Fold each odd exponent into the input by CRT, leaving just one evaluation."""
    assert prod(values.values()) == modulus
    folded = 0
    for k, n in values.items():
        cofactor = modulus // n
        folded += pow(point, k, n) * cofactor * pow(cofactor, -1, n)
    folded %= modulus
    relation = fmpz_poly(initial(modulus, folded, 4).tolist()[0])
    assert gcd(int(relation.content()), modulus) == 1
    assert relation(folded) % modulus == 0
    for _ in range(depth):
        relation = square_roots(relation, modulus)
    expected = prod(n for n in values.values() if fmpz(n).is_prime())
    assert gcd(modulus, int(relation(-1))) == expected


def controls():
    rng = Random(4681101)
    degree = 4
    x = fmpz_poly([0, 1])
    labels = primes = proposed = frames = links = coefficient_bits = residue_bits = 0
    nonunits = 0
    fallbacks = 0
    exact = 0
    for q in (20, 24, 28, 32, 36, 40):
        values = {}
        for k in range(1, 1500, 30):
            n = 1 + (k << q)
            if all(n % p for p in range(2, 128)):
                values[k] = n
            if len(values) == 8:
                break
        assert len(values) == 8
        modulus = lcm(*values.values())
        # A size-only exclusion for the reduced examples.
        order_bits = 1 + (max(values.values()).bit_length() + 1) // 2
        assert (2**order_bits - 1) ** 2 > max(values.values())
        depth = order_bits - 1 + degree.bit_length() - 1
        assert depth < q
        for _ in range(4):
            u = rng.getrandbits(4 * (q + 32) + 128)
            nonunits += gcd(u, modulus) != 1
            assert all(u % n for n in values.values())
            state = 3 * u * u % modulus
            previous = None
            for t in range(q):
                assert state == pow(3 * u * u, 1 << t, modulus)
                relation = fmpz_poly(initial(modulus, state, degree).tolist()[0])
                assert relation and relation(state) % modulus == 0
                if t == q - 1 - depth:
                    seed = relation
                    if gcd(int(seed.content()), modulus) != 1:
                        seed = x - state
                        fallbacks += 1
                    exact_suffix(seed, state, depth, modulus, values)
                    contaminated = (x - state) * (x + 1) * (x**2 - 3)
                    exact_suffix(contaminated, state, depth, modulus, values)
                    pooled_suffix(state, depth, modulus, values)
                    exact += 2 * len(values)
                width = max(abs(int(c)).bit_length() for c in relation.coeffs())
                coefficient_bits += width * (degree + 1)
                residue_bits += modulus.bit_length()
                frames += 1
                if previous is not None:
                    result = abs(int(previous.resultant(relation(x**2))))
                    assert result % modulus == 0
                    links += bool(result)
                previous = relation
                if t + 1 < q:
                    state = state * state % modulus
            for k, n in values.items():
                is_prime = bool(fmpz(n).is_prime())
                assert (pow(state, k, n) == n - 1) == is_prime
                # A prime forces the terminal polynomial and X^k+1 to share a root.
                flag = relation.resultant(x**k + 1) % n == 0
                assert not is_prime or flag
                labels += 1
                primes += is_prime
                proposed += int(flag)
    print(
        "Label trials, prime occurrences, proposals, nonunits",
        labels,
        primes,
        proposed,
        nonunits,
    )
    print(
        "Frames, nonzero links, dense/ordinary bits",
        frames,
        links,
        coefficient_bits,
        residue_bits,
    )
    print("Exact suffix checks and fallbacks", exact, fallbacks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    print("Random bytes", (4 * (Q + 32) + 128 + 7) // 8)
    order_bits, descent = schedule(Q, 32)
    assert Q % 3 and order_bits == 83_066_437
    print(
        "Order bits, descent, degree-four suffix", order_bits, descent, order_bits + 1
    )
    budget(32, 14, 70_000, 21, 3, 32, 1031, 14)
    budget(256, 18, 78_000, 84, 10, 1, 65537, 23)
    controls()
