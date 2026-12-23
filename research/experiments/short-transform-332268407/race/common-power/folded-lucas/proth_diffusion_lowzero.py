"""Contract the two removed digits at the zero key of a grouped response."""

from itertools import product
from time import process_time

from flint import ctx

from proth_diffusion_bands import monomials, rank
from proth_diffusion_boundary import transpose
from proth_diffusion_compose import apply
from proth_diffusion_highdigits import branches
from proth_diffusion_scalar import multiply, power, square
from proth_diffusion_trunc import section
from proth_diffusion_windows import normalized


BITS = tuple(product(range(2), repeat=2))
BASE = {(1, 0, 0, 0, 0, 0), (3, 0, -1, -1, 0, 0),
        (5, 0, -1, 0, -1, 0), (6, 0, 0, -1, -1, 0)}
SQUARES = (0, 1, 0, 0, 0, 0)


def machine(exact):
    """Low-to-high scan on (x, delta), with an optional delay for the first one of x."""
    start = BASE if exact else BASE | {SQUARES}
    seeds = set(start)
    if exact:
        seeds.update((d, 0, 0, 0, -1, 0) for d in range(8))
    rows = sorted(seeds)
    ids = {row: i for i, row in enumerate(rows)}
    matrices = [[] for _ in BITS]
    for d, s, a, b, c, _ in rows:
        for matrix, (i, j) in zip(matrices, BITS, strict=True):
            value = 0
            for child in section({(d-i+16*j, s, a, b, c-2*i, 0)}):
                if child not in ids:
                    ids[child] = len(rows)
                    rows.append(child)
                value |= 1 << ids[child]
            matrix.append(value)
    initial = sum(1 << ids[row] for row in start)
    goal = sum(1 << i for i, row in enumerate(rows) if row[0] == row[1] == 0)
    if exact:
        # A first set bit of x at even position p brings in t^(2^p).
        base = len(rows)
        initial |= 1 << base
        for odd, d in product(range(2), range(16)):
            for matrix, (i, j) in zip(matrices, BITS, strict=True):
                degree = (d+16*j)//2
                value = 0
                if d % 2 == 0:
                    if i == 0:
                        value = 1 << (base+16*(1-odd)+degree)
                    elif not odd:
                        value = 1 << ids[degree, 0, 0, 0, -1, 0]
                matrix.append(value)
    return matrices, initial, goal


def evaluate(machine_data, x, delta):
    matrices, row, goal = machine_data
    for _ in range(max(x, delta).bit_length()):
        row = apply(row, matrices[2*(x % 2)+delta % 2])
        x //= 2
        delta //= 2
    return (row & goal).bit_count() % 2


def dimensions(machine_data):
    def close(first, matrices):
        basis = (first,)
        while True:
            new = [apply(row, matrix) for row in basis for matrix in matrices]
            following = normalized([*basis, *new])
            if following == basis:
                return basis
            basis = following

    matrices, initial, goal = machine_data
    forward = close(initial, matrices)
    backward = close(goal, [transpose(matrix) for matrix in matrices])
    minimal = rank(sum(((row & col).bit_count() % 2) << i for i, col in enumerate(backward))
                   for row in forward)
    return len(matrices[0]), len(forward), len(backward), minimal


def direct(x, delta, scale):
    """Literal finite profiles at scale G, or use the D=0 budget for larger controls."""
    bound = scale if scale else 4*x//14+1
    result = 0
    for s1 in range(bound):
        u1 = s1+2*x
        if s1 & ~(2*u1+1):
            continue
        cap = scale if scale else (4*x-64*delta-14*s1)//3+1
        for s0 in range(cap):
            u = s0+2*u1
            if s0 & ~(2*u+1):
                continue
            sigma = u & -u
            if sigma.bit_length() % 2 == 0:
                continue
            first = u-4*(s0+4*s1+16*delta)-sigma
            second = first+2*u
            if scale:
                q, p = 2*u1//scale, 2*u//scale
                degree, other = -(first//scale), -(second//scale)
                if (q, p-2*q, degree-other-p, degree) != (0, 0, 0, 0):
                    continue
                first %= scale
                second %= scale
            if first >= 0 and not first & second:
                result ^= 1
    return result


def compose(poly, inner, size):
    result = 0
    for i in reversed(range(poly.bit_length())):
        result = multiply(result, inner, size) ^ (poly >> i & 1)
    return result


def columns(size):
    """Construct the formal compositional inverse and expand all compatible columns."""
    roots = [unit for order, unit in branches(1, 2, 4*size)]
    x = (square(roots[2]) << 1) % (1 << size)
    inverse = 2
    while True:
        following = 2 ^ compose(x ^ 2, inverse, size)
        if following == inverse:
            break
        inverse = following
    assert compose(x, inverse, size) == 2
    # The two sections need four times the requested precision.
    series = sum(1 << (1 << i) for i in range(0, (4*size).bit_length(), 2))
    raw = multiply(series, multiply(roots[0], roots[1], 4*size), 4*size)
    raw = multiply(raw, power(roots[2], -2, 4*size), 4*size)
    b = sum(1 << (i//4) for i in monomials(raw) if not i % 4)
    first = compose(b, inverse, size)
    advance = sum(1 << (16*i) for i in monomials(inverse) if 16*i < size)
    result = [first]
    for _ in range(size//16+1):
        result.append(multiply(result[-1], advance, size))
    return result


def controls(exact, compatible):
    checked = 0
    for scale in (64, 128, 256):
        for x in range(1, scale//12+1):
            for delta in range(4):
                assert direct(x, delta, scale) == evaluate(exact, x, delta)
                checked += 1
    print("Literal finite profiles", checked)

    table = columns(257)
    checked = ones = matching = 0
    for x in range(1, 257):
        for delta in range(x//16+2):
            value = evaluate(exact, x, delta)
            assert direct(x, delta, 0) == value
            checked += 1
            ones += value
            extension = evaluate(compatible, x, delta)
            assert extension == table[delta] >> x & 1
            if (8*delta) % (x & -x) == 0:
                assert value == extension
                matching += 1
    assert evaluate(exact, 32, 1) == 0 and evaluate(compatible, 32, 1) == 1
    assert (checked, ones, matching) == (2448, 1043, 2339)
    print("Direct and inverse checks, ones, overlap", checked, ones, matching)
    for delta in range(256):
        assert [evaluate(exact, 16*delta+i, delta) for i in range(4)] == [0, 0, 0, 1]


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert section(section({(4, 0, 0, 0, -2, 0)})) == BASE
    assert section(section({(0, 1, 1, 1, -2, 0)})) == BASE | {SQUARES}
    exact = machine(True)
    compatible = machine(False)
    sizes = dimensions(exact)
    assert sizes == (298, 296, 202, 200)
    assert len(compatible[0][0]) == 804
    print("Exact state count, reachable, observable, minimal", *sizes)
    print("Compatible series states", len(compatible[0][0]))
    controls(exact, compatible)
    print("CPU seconds", round(process_time()-start, 4))
