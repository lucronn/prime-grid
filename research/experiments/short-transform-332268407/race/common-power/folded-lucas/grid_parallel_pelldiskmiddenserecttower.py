"""Compress a ring-class orbit to one radical and bound the required radicand heights."""

from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx, fmpz_poly, fq_default_ctx

from grid_parallel_pelldiskmiddenserectangle import A, B

PRIME = 433
DEGREE = 16
ZETA = 151


def size_bounds():
    # m = 2^binary * 3^ternary, f = 12m. Only the smaller power is formed.
    binary, ternary = 83_048_000, 13_485
    assert binary + 2 <= A // 2 and ternary + 1 <= (B - 1) // 2
    lower = binary + (3**ternary).bit_length() - 1
    assert lower == 83_069_373
    assert 3 * 12**2 > 2 ** (166_138_754 - 2 * lower)
    assert 5**20 > 2**46
    bits = 332_277_508
    depth = lower - 32
    assert 20 * (bits + 1) < 2**33
    count = (lower + 53) // 54
    assert 20 * bits * count < 2**54
    print(
        "Lift bit exponent, minimum binary depth, minimum short radicands",
        lower,
        depth,
        count,
    )


def class_endpoints(field):
    """Follow all branches of the level-two edge recurrence up to conductor 128."""
    edges = [field(-16)]
    for _ in range(6):
        children = []
        for r in edges:
            root = (r + 64).sqrt()
            for v in (root, -root):
                s = (v - 8) ** 2 / (v + 8)
                assert (s + 16) ** 3 / s == (r + 256) ** 3 / r**2
                children.append(s)
        edges = children
    vertices = [(r + 256) ** 3 / r**2 for r in edges]
    assert len({tuple(j.to_list()) for j in vertices}) == 64
    return sorted(vertices, key=lambda j: tuple(j.to_list()))


def check_polynomial(vertices):
    # Independent computation over the integers, followed by reduction at 433.
    poly = fmpz_poly.hilbert_class_poly(-3 * 128**2)
    assert poly.degree() == len(vertices)
    coefficients = [int(c) % PRIME for c in reversed(list(poly))]
    for root in vertices:
        value = 0
        for c in coefficients:
            value = root * value + c
        assert value == 0


def recover_orbit(field, root):
    orbit = [root.frobenius(k) for k in range(DEGREE)]
    assert root.frobenius(DEGREE // 2) != root
    sums = [
        sum(pow(ZETA, -j * k, PRIME) * value for k, value in enumerate(orbit))
        for j in range(DEGREE)
    ]
    radical = sums[1]
    assert radical != 0 and radical.frobenius() == ZETA * radical
    radicand = radical**DEGREE
    assert radicand.frobenius() == radicand and radicand ** (
        (PRIME - 1) // 2
    ) == -field(1)
    coefficients = [v / radical**j for j, v in enumerate(sums)]
    assert all(c.frobenius() == c for c in coefficients)
    recovered = []
    for k in range(DEGREE):
        y = pow(ZETA, k, PRIME) * radical
        value = field(0)
        for c in reversed(coefficients):
            value = value * y + c
        recovered.append(value / DEGREE)
    assert recovered == orbit
    return int(radicand.to_list()[0]), orbit


def example():
    assert fmpz(PRIME).is_prime() and PRIME == 1 + 3 * 12**2
    assert PRIME % 48 == 1 and pow(ZETA, 8, PRIME) == PRIME - 1
    x = fmpz_mod_poly_ctx(PRIME).gen()
    field = fq_default_ctx(modulus=x**16 + 5, var="w")
    start = process_time()
    vertices = class_endpoints(field)
    check_polynomial(vertices)
    covered = set()
    radicands = []
    for root in vertices:
        if tuple(root.to_list()) in covered:
            continue
        a, orbit = recover_orbit(field, root)
        radicands.append(a)
        covered.update(tuple(value.to_list()) for value in orbit)
    assert covered == {tuple(root.to_list()) for root in vertices}
    assert len(radicands) == 4 and radicands[0] == 141
    print(
        "Class roots, orbit radicands, CPU seconds",
        len(covered),
        radicands,
        process_time() - start,
    )


if __name__ == "__main__":
    ctx.threads = 1
    size_bounds()
    example()
