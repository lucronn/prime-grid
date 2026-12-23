"""Base-three Proth certificate for N = 1 + (1 + 30j) 2^q."""

from argparse import ArgumentParser
from random import Random
from statistics import median
from time import process_time

import gmpy2 as gmp
from flint import ctx, fmpz

from suffix import schedule
from suffix import verify as reference_verify

Q = 332_192_812
WIDTH = 1 << 27


class Dense:
    """Ordinary signed residues for generation and a scaled check of the suffix."""

    def __init__(self, q, j):
        if not isinstance(q, int) or not isinstance(j, int):
            raise TypeError("Expected integer exponent and label")
        k = 1 + 30 * j
        if not 0 <= j < WIDTH or q % 12 != 4 or k.bit_length() > q:
            raise ValueError("Unsupported dense Proth label")
        self.s = schedule(q, k.bit_length()).order_bits
        self.k = gmp.mpz(k)
        self.q = q
        self.n = (self.k << q) + 1

    def square_run(self, value, steps):
        """Ordinary signed state, magnitude below N, with one short division."""
        for _ in range(steps):
            high, low = gmp.f_divmod_2exp(value * value, self.q)
            quotient, digit = divmod(high, self.k)
            value = low + (digit << self.q) - quotient
        return value

    def scale(self, value):
        """Convert a canonical residue to signed v = 2^q value mod N."""
        quotient, digit = divmod(value, self.k)
        return (digit << self.q) - quotient

    def scaled_run(self, value, steps):
        """Montgomery state, magnitude below N. The dividend has at most 64 bits."""
        for _ in range(steps):
            high, low = gmp.f_divmod_2exp(value * value, self.q)
            folded = high - self.k * low
            carry = (folded >> self.q) // self.k
            value = folded - ((carry * self.k) << self.q) - carry
        return value


def generate(q, j):
    """Return canonical integers for the saved witness and the full Proth residue."""
    ring = Dense(q, j)
    value = gmp.mpz(3)
    for bit in bin(ring.k)[3:]:
        value = ring.square_run(value, 1)
        if bit == "1":
            value = gmp.t_mod(3 * value, ring.n)
    value = ring.square_run(value, q - ring.s)
    witness = int(value % ring.n)
    value = ring.square_run(value, ring.s - 1)
    return witness, int(value % ring.n)


def verify(q, j, witness):
    """Prove primality from an untrusted canonical residue using the suffix lemma."""
    ring = Dense(q, j)
    if not isinstance(witness, (int, gmp.mpz)) or not 0 <= witness < ring.n:
        raise ValueError("Expected a canonical residue")
    scaled = ring.scale(gmp.mpz(witness))
    result = ring.scaled_run(scaled, ring.s - 1)
    return result % ring.n == ring.n - (gmp.mpz(1) << q)


def reduced():
    """Compare the generator and both suffix verifiers with direct primality tests."""
    labels = primes = 0
    for q in (328, 400, 484):
        positive = []
        for j in (*range(64), *range(WIDTH - 64, WIDTH)):
            ring = Dense(q, j)
            assert ring.n % 120 == 17
            n = int(ring.n)
            prime = bool(fmpz(n).is_prime())
            witness, residue = generate(q, j)
            assert witness == gmp.powmod(3, (n - 1) >> ring.s, n)
            assert residue == gmp.powmod(3, (n - 1) // 2, n)
            assert (residue == n - 1) == prime
            assert verify(q, j, witness) == prime
            assert reference_verify(int(ring.k), q, 1, witness) == prime
            assert verify(q, j, n - witness) == prime
            assert not verify(q, j, 1)
            if prime:
                positive.append(j)
            labels += 1
        primes += len(positive)
        print("Reduced q, prime labels", q, positive)
    assert (labels, primes) == (384, 8)
    print("Reduced labels, accepted", labels, primes)


def boundaries():
    """Exercise both signs, both endpoints, and carries on deterministic inputs."""
    rng = Random(Q)
    checks = 0
    for q in (328, 400, 484):
        block = 1 << q
        for j in (0, 10, WIDTH - 1):
            ring = Dense(q, j)
            n = int(ring.n)
            edges = {0, 1, block - 1, block, block + 1, n // 2, n - 2, n - 1}
            edges.update(rng.randrange(n) for _ in range(16))
            for edge in sorted(edges):
                if edge >= n:
                    continue
                for sign in (1, -1):
                    value = gmp.mpz(sign * edge)
                    direct = ring.square_run(value, 1)
                    scaled = ring.scaled_run(value, 1)
                    assert abs(direct) < n and abs(scaled) < n
                    expected = edge * edge % n
                    assert direct % n == (scaled * block) % n == expected
                    assert ring.scale(value % n) % n == (value * block) % n
                    checks += 1
    print("Signed states checked", checks)


def benchmark(q, j, steps):
    """Median CPU time in microseconds per square, excluding setup and conversion."""
    ring = Dense(q, j)
    seed = gmp.mpz(Random(q + j).randrange(int(ring.n) // 2, int(ring.n)))
    scaled = ring.scale(seed)
    modulus = fmpz(int(ring.n))
    start_value = fmpz(int(seed))
    exponent = 1 << steps

    def flint_remainder():
        value = start_value
        for _ in range(steps):
            value = value * value % modulus
        return value

    def power():
        return gmp.powmod(seed, exponent, ring.n)

    def signed_squares():
        return ring.square_run(seed, steps)

    def scaled_squares():
        return ring.scaled_run(scaled, steps)

    methods = (flint_remainder, power, signed_squares, scaled_squares)
    target = power()
    expected_scaled = ring.scale(target) % ring.n
    samples = {method: [] for method in methods}
    for rotation in range(len(methods)):
        for method in methods[rotation:] + methods[:rotation]:
            start = process_time()
            result = method()
            samples[method].append((process_time() - start) * 1e6 / steps)
            expected = expected_scaled if method is scaled_squares else target
            assert int(result) % ring.n == expected
    times = [median(samples[method]) for method in methods]
    print(
        "Bits, j, steps, FLINT, GMP, signed, scaled, FLINT/scaled",
        ring.n.bit_length(),
        j,
        steps,
        *(round(t, 2) for t in times),
        round(times[0] / times[-1], 2),
    )


def prize():
    """Check schedule counts without constructing or powering a target integer."""
    assert Q % 12 == 4 and pow(2, Q, 120) == 16
    for j, expected in (
        (10, (83_057_873, 2148)),
        (24, (83_058_397, 2038)),
        (WIDTH - 1, (83_066_437, 1139)),
    ):
        k = 1 + 30 * j
        bits = k.bit_length()
        s, limit = schedule(Q, bits)
        assert (s, limit) == expected
        h = 4 * s - Q
        assert 6 + (2 * limit + 1) * bits <= h <= s
        assert limit * (h - 1 - 2 * bits) >= Q - 3 * s + bits + 2
        assert bits <= 32 and (k**2).bit_length() <= 64
        save = Q - s + bits - 1
        finish = save + s - 1
        print(
            "j, k, order bits, save, finish, verify, total, triples",
            j,
            k,
            s,
            save,
            finish,
            s - 1,
            finish + s - 1,
            k.bit_count() - 1,
        )


def full_size():
    """Compare two actual Proth steps at the first survivor after archive reuse."""
    ring = Dense(Q, 24)
    assert ring.k == 721
    # At step 18 the power still fits exactly. The next two need reduction.
    ordinary = gmp.mpz(3) ** (721 << 18)
    assert ordinary < ring.n and 2 * ordinary.bit_length() - 1 > ring.n.bit_length()
    scaled = ring.scale(ordinary)
    assert (ordinary + ring.k * scaled) % ring.n == 0
    for step in (19, 20):
        bits = ordinary.bit_length()
        start = process_time()
        ordinary = ring.square_run(ordinary, 1)
        middle = process_time()
        scaled = ring.scaled_run(scaled, 1)
        end = process_time()
        assert abs(ordinary) < ring.n and abs(scaled) < ring.n
        assert (ordinary + ring.k * scaled) % ring.n == 0
        print(
            "Step, input bits, producer and scaled CPU seconds, low 64 bits",
            step,
            bits,
            round(middle - start, 6),
            round(end - middle, 6),
            hex(int((ordinary % ring.n) & ((1 << 64) - 1))),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full-size", action="store_true", help=full_size.__doc__)
    args = parser.parse_args()
    start = process_time()
    prize()
    if args.full_size:
        full_size()
    reduced()
    boundaries()
    for exponent, count in (
        (8_236, 128),
        (32_812, 64),
        (131_116, 32),
        (524_332, 16),
        (1_048_684, 12),
    ):
        assert exponent % 64 == Q % 64
        benchmark(exponent, 10, count)
    benchmark(1_048_684, WIDTH - 1, 12)
    print("CPU seconds", process_time() - start)
