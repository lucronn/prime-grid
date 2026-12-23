"""Replay the sparse-shift bound for the cofactor of M334424399."""

from collections import deque

from flint import arb, ctx, fmpq, fmpz

P = 334424399
F = 17055644349001
D = 600
CUTOFF = 6 * D


def cofactor_mod(m):
    return (pow(2, P, F * m) - 1) // F


def verify_target():
    assert fmpz(P).is_prime() and fmpz(F).is_prime()
    assert F == 2 * P * 25500 + 1
    assert pow(2, P, F) == 1 and cofactor_mod(F) != 0
    assert cofactor_mod(24) == 7
    assert cofactor_mod(2 * P**2) == 1 + 2 * P * 205137442
    for factor in (arb(15) / 16, arb(1)):
        logarithm = (P * arb(2).log() + (factor / F).log()) / arb(10).log()
        assert logarithm.floor().unique_fmpz() == 100671762


def weight_bounds(direction):
    """Trapezoid minorant (-1) or majorant (+1) of the middle third."""
    width = fmpq(1, 3) + fmpq(direction, D)
    scale = 2 * D / arb.pi() ** 2
    grouped = arb(0)
    for odd in range(1, CUTOFF + 1, 2):
        n = odd
        total = arb(0)
        while n <= CUTOFF:
            sine_product = arb(n * width).sin_pi() * arb(fmpq(n, D)).sin_pi()
            total += (-1) ** n * scale * sine_product / n**2
            n *= 2
        grouped += abs(total)
    tail = scale / CUTOFF
    # Frequencies divisible by F have sum P instead of the Gauss bound.
    error = arb(F).sqrt() * (grouped + tail) + arb(P) * D / (3 * F**2)
    bound = arb(width) * P + direction * error
    print("direction", direction, "grouped", grouped, "bound", bound)
    return bound


def check_every_residue(bits):
    """Find shortest signed sums by BFS, independently of nonadjacent form."""
    modulus = 2**bits - 1
    steps = [sign * 2**i for i in range(bits) for sign in (-1, 1)]
    distance = [-1] * modulus
    distance[0] = 0
    queue = deque([0])
    while queue:
        x = queue.popleft()
        for step in steps:
            y = (x + step) % modulus
            if distance[y] == -1:
                distance[y] = distance[x] + 1
                queue.append(y)
    for x, expected in enumerate(distance):
        y = x
        count = 0
        for _ in range(bits):
            count += modulus < 3 * y < 2 * modulus
            y = (2 * y) % modulus
        assert count == expected, (bits, x, count, expected)
    return modulus


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to keep the verification checks.")
    ctx.threads = 1
    ctx.prec = 100
    verify_target()
    assert weight_bounds(-1).ceil().unique_fmpz() == 105602623
    assert weight_bounds(1).floor().unique_fmpz() == 117432316
    print("BFS residues", sum(check_every_residue(b) for b in range(3, 14, 2)))
