"""A five-step proof from one saved residue for the centered Proth family."""

from time import process_time

from flint import ctx, fmpz
from gmpy2 import jacobi, powmod

from grid_parallel_pelldiskmidcenter import SIZE, Q, label

ORDER_BITS = 89_781_864


def supported(q, j, r):
    """Check the certificate bounds using only the small parameters."""
    if not all(isinstance(v, int) for v in (q, j, r)):
        return False
    if not 0 <= j < SIZE or q % 20 != 8 or not q // 2 < r < q:
        return False
    b = 2 * r - q
    length_bits = 2 * q - 3 * r
    upper = (27 + 50 * j) ** 2
    return (
        (5 * q + 2) % 9 != 0
        and 4 * b <= length_bits
        and (64 * upper**12).bit_length() <= 14 * b - 3 * length_bits
        and (128 * upper**20).bit_length() <= 22 * b - 4 * length_bits
        and (2 * upper**5).bit_length() <= 5 * b - length_bits
    )


def runs(q, j):
    """Squarings before each doubling in the exponent 2^q + d^2 - 10."""
    block = (27 + 50 * j) ** 2 - 10
    cursor = q - 1  # The initial residue 4 already handles the leading 10.
    while block:
        position = block.bit_length() - 1
        if position >= cursor:
            raise ValueError("Overlapping exponent blocks")
        yield cursor - position
        cursor = position
        block -= 1 << position
    assert cursor == 0


def generate(q, j, r):
    """Return the canonical checkpoint and the final quartic test residue."""
    if not supported(q, j, r):
        raise ValueError("Unsupported certificate parameters")
    n = label(fmpz(1) << (q // 2), j)
    value = fmpz(4)
    for run in runs(q, j):
        for _ in range(run):
            value = value * value % n
        value <<= 1
        if value >= n:
            value -= n
    for _ in range(q - r - 1):
        value = value * value % n
    checkpoint = value
    for _ in range(r - 1):
        value = value * value % n
    return checkpoint, value


def verify(q, j, r, witness):
    """Accepting proves primality, regardless of how the witness was generated."""
    if not supported(q, j, r):
        raise ValueError("Unsupported certificate parameters")
    n = label(fmpz(1) << (q // 2), j)
    if not isinstance(witness, (int, fmpz)) or not 0 <= witness < n:
        raise ValueError("Expected a canonical residue")
    value = fmpz(witness)
    for _ in range(r - 1):
        value = value * value % n
    return value == n - 1


def polynomials(c):
    """Check all six coefficient bounds in the descent by synthetic division."""
    constants = (
        1,
        c,
        c**2 + 25,
        c**3 + 75 * c,
        c**4 + 150 * c**2 + 1250,
        c**5 + 250 * c**3 + 6250 * c,
    )
    assert constants[3] % 8 == 4
    coefficients = [1]  # Highest degree first.
    for degree, expected in enumerate(constants):
        assert len(coefficients) == degree + 1 and min(coefficients) >= 0
        quotient = []
        value = coefficients[0]
        for coefficient in coefficients[1:]:
            quotient.append(value)
            value = c * value + coefficient
        assert value == expected <= (c + 10) ** degree
        if degree < 5:
            coefficients.append(0)
            for i, term in enumerate(quotient, 2):
                coefficients[i] += 25 * term


def reduced():
    """Check all admissible lengths for representative reduced labels."""
    total = accepted = 0
    positives = []
    for q in (708, 1008, 1408, 1708, 1808, 2168):
        rows = checks = 0
        for j in (0, 1, 2, 16, 19):
            upper = (27 + 50 * j) ** 2
            c = upper - 10
            polynomials(c)
            lengths = []
            for r in range(q // 2 + 1, 6 * q // 11 + 2):
                scale = 1 << (2 * r - q)
                length = 1 << (2 * q - 3 * r)
                direct = (
                    (5 * q + 2) % 9 != 0
                    and length % scale**4 == 0
                    and 64 * upper**12 * length**3 < scale**14
                    and 128 * upper**20 * length**4 < scale**22
                    and 2 * upper**5 * length < scale**5
                )
                assert supported(q, j, r) == direct
                if direct:
                    assert (5 * q - 9 * r + 2) % 9
                    assert scale > c and 250_000 * length < scale**7
                    lengths.append(r)
            if not lengths:
                continue
            n = label(1 << (q // 2), j)
            prefix = 2
            for run in runs(q, j):
                prefix = (prefix << run) + 1
            assert prefix == (1 << q) + c
            assert prefix << q == 25 * (n - 1)
            assert (n - 1) >> q < 1 << q
            base = next(a for a in range(3, 256, 2) if jacobi(a, n) == -1)
            prime = powmod(base, (n - 1) // 2, n) == n - 1
            if prime:
                positives.append((q, j, base))
            final = powmod(2, 25 * (n - 1) // 4, n)
            assert prime == (final == n - 1)
            for r in lengths:
                witness, residue = generate(q, j, r)
                exponent, rem = divmod(25 * (n - 1), 1 << (r + 1))
                assert rem == 0 and int(witness) == powmod(2, exponent, n)
                assert int(residue) == final
                decision = verify(q, j, r, witness)
                assert decision == prime and not verify(q, j, r, 1)
                accepted += decision
                checks += 1
            rows += 1
        print("q, labels, checkpoints", q, rows, checks)
        total += checks
    assert positives == [(1708, 2, 3), (1808, 16, 3), (2168, 0, 7)]
    assert (total, accepted) == (80, 14)
    print("Accepted labels with independent Proth bases", positives)
    print("Total, accepted", total, accepted)


def prize():
    assert Q == 166_096_408 and SIZE == 1 << 27
    r = ORDER_BITS
    b = 2 * r - Q
    length_bits = 2 * Q - 3 * r
    assert (b, length_bits, (5 * Q + 2) % 9) == (13_467_320, 62_847_224, 4)
    budgets = (14 * b - 3 * length_bits, 22 * b - 4 * length_bits, 5 * b - length_bits)
    assert budgets == (808, 44_892_144, 4_489_376)
    upper = (27 + 50 * (SIZE - 1)) ** 2
    bits = tuple(
        v.bit_length() for v in (64 * upper**12, 128 * upper**20, 2 * upper**5)
    )
    assert bits == (790, 1313, 328)
    assert supported(Q, SIZE - 1, r) and not supported(Q, SIZE - 1, r - 1)
    assert (upper - 10).bit_length() == 66
    for j in (0, 19, SIZE - 1):
        polynomials((27 + 50 * j) ** 2 - 10)
        steps = list(runs(Q, j))
        assert sum(steps) == Q - 1 and len(steps) <= 66
    assert len(list(runs(Q, 19))) == 10
    save = Q - 1 + Q - r - 1
    finish = save + r - 1
    assert (save, finish, finish + r - 1) == (242_410_950, 332_192_813, 421_974_676)
    print("Bit costs and budgets", bits, budgets)
    print("Save, finish, finish plus recheck", save, finish, finish + r - 1)
    print("Verification squarings, saved from q-2", r - 1, Q - r - 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    prize()
    reduced()
    print("CPU seconds", process_time() - start)
