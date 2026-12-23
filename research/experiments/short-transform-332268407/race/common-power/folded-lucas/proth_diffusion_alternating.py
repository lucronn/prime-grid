"""A universal repeated section of E(Q) U^2 and its exact theta-root transfer."""

from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_highdigits import branches
from proth_diffusion_scalar import down, multiply, power, square
from proth_diffusion_slope import direct
from proth_diffusion_weightsections import in_delta
from proth_eta import DEPTH, EXPONENT
from proth_eta_paths import substitute


def euler(size):
    bits = 1
    for n in range(1, isqrt(2 * size) + 1):
        for sign in (-1, 1):
            k = n * (3 * n + sign) // 2
            if k < size:
                bits ^= 1 << k
    return bits


def sparse_u(size):
    bits = 0
    k = 0
    while k < size:
        bits |= 1 << k
        k = 4 * k + 1
    return bits


def split(exponent, roots):
    """Return power shifts and root powers after writing each term as X^d times a square."""
    if not roots:
        yield exponent, ()
        return
    j = len(roots)
    top = roots[-1]
    lower = roots[:-1]
    if top % 2 and lower:
        lower = (*lower[:-1], lower[-1] - 1)
    for use_power in range(1 + top % 2):
        degree = exponent + ((1 << j) - 1) * use_power
        for shift, row in split(degree, lower):
            yield shift, (*row, (top + 1) // 2 - use_power)


def advance(rows, i):
    """Extract bit i mod 2 and normalize by the new even section of f."""
    next_rows = set()
    if i % 2:
        next_rows.add((-(1 << i), (0,) * i + (1,)))
    for exponent, roots in rows:
        for shift, row in split(exponent, roots):
            attach = (shift - i) % 2
            degree = shift // 2
            if attach:
                degree += 1 - i % 2 - (1 << i)
            next_rows.symmetric_difference_update(((degree, (*row, attach)),))
    return next_rows


def evaluate(rows, roots, size):
    """Substitute the actual branches, with every Laurent shift accounted for."""
    units = [{0: 1, 1: root, -1: power(root, -1, size)} for _, root in roots]
    result = 0
    for exponent, row in rows:
        degree = exponent + sum(
            k * order for k, (order, _) in zip(row, roots, strict=True)
        )
        assert degree >= 0
        if degree < size:
            product = 1
            for k, choices in zip(row, units, strict=True):
                if k:
                    product = multiply(product, choices[k], size - degree)
            result ^= product << degree
    return result


def replay():
    depth = 9
    size = 32
    mask = (1 << size) - 1
    width = size << depth
    f = in_delta(euler(width), width)
    normalized = multiply(f, square(sparse_u(width)), width)
    roots = list(branches(pow(3, -1, 4 << depth), depth - 1, size))
    rows = set()
    lengths = []
    for i in range(depth + 1):
        correction = evaluate(rows, roots[:i], size)
        seed = sparse_u(size) if i % 2 else square(sparse_u(size))
        section = multiply(f & mask, seed ^ correction, size)
        assert section == normalized & mask, (i, section, normalized & mask)
        if i % 2 == 0:
            # Reverse the shared transform entirely in the q variable.
            labels = multiply(
                power(euler(size), 16, size), substitute(section, size), size
            )
            expected = sum(
                (len(direct(1 + ((2 + 3 * t) << (i + 3)))) % 2) << t
                for t in range(size)
            )
            assert labels == expected
        lengths.append(len(rows))
        if i in (4, 6, 8):
            r = i - 2
            final = (29 * (1 << (r - 2)) - 2) // 3
            branch = list(branches(pow(3, -1, 4 << i), i - 1, final + 1))
            bit = evaluate(rows, branch, final + 1) >> final
            raw = [len(direct(1 + (h << (2 * r + 3)))) % 2 for h in (5, 29)]
            assert bit == raw[0] ^ raw[1]
            print("Midpoint r, index, bit, raw at 5 and 29", r, final, bit, raw)
        if i == depth:
            break
        even = down(f)
        odd = down(f >> 1)
        order, unit = roots[i]
        assert order >= (1 << i)
        ratio = (unit << (order - (1 << i))) & mask
        assert multiply(even & mask, ratio, size) == odd & mask
        rows = advance(rows, i)
        f = even
        normalized = down(normalized >> (i % 2))
    assert lengths == [0, 0, 1, 4, 19, 56, 200, 690, 2672, 10358]
    print("Root terms", lengths)
    print(
        "Ratio, alternating coefficient and two-square checks",
        size * depth,
        size * (depth + 1),
        size * (depth // 2 + 1),
    )


def target():
    assert DEPTH == 166096402 and EXPONENT == 2 * DEPTH + 3
    assert (1 + 5 * pow(2, EXPONENT, 49)) % 49 == 21
    # At i=r+2 the remaining index is (29*2^(r-2)-2)/3.
    # c_i=(32*2^(r-2)+1)/3. The sparse U^2 cannot hit there.
    assert DEPTH % 2 == 0 and (29 * pow(2, DEPTH - 2, 3) - 2) % 3 == 0
    height = 2 + 3 * 9
    assert 24 < height < 32
    # An odd square at 1 mod 2^(r-1) first exceeds 1 at (2^(r-2)-1)^2.
    assert DEPTH >= 10 and (2 ** (10 - 2) - 1) ** 2 > 21 * 2 ** (10 - 1) + 1
    print("Cut after bits, remaining index bits", DEPTH + 2, DEPTH + 2)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    replay()
    target()
    print("CPU seconds", round(process_time() - start, 4))
