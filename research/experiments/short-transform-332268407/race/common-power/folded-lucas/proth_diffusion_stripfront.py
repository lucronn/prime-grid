"""Combine complete upper weight intervals with the low digit equations."""

from collections import Counter
from functools import cache
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bands import monomials, radix_rows
from proth_diffusion_mixed import groups
from proth_diffusion_mixedcheck import direct, lift, pack_inputs, upper_costs
from proth_diffusion_recode import children, combine, impose, parity, reduce_row, select
from proth_diffusion_scalar import multiply, power
from proth_diffusion_shiftfree import PRIMES, RAW, primitive, raw_table, raw_zero
from proth_diffusion_slope import direct as square_points
from proth_diffusion_strips import MASK as TWELVE

FOUR = sum(RAW[a, h] for a in (1, 15) for h in (28, 29))
SOLUTION = int(
    "3019f84cf4f12002d016da16d5ee3d233c2e1de52bb58c0010260f2781b95d02"
    "014025400511a6084399b863949efb0920da24d0438931007000cb194775e0",
    16,
)


def offsets(a, size):
    return [b for b in range(a, 2 * size + a, 2) if b % 32 in (a, 32 - a)]


def inverse_h(a, size):
    """Invert the Lambert denominator through degree size-1."""
    denominator = combine(
        1 << i for b in offsets(a, size) for i in range((b - a) // 2, size, b)
    )
    inverse = power(denominator, -1, size)
    assert multiply(inverse, denominator, size) == 1
    return inverse


def series(inverse, a, b, size):
    return combine(inverse << i for i in range((b - a) // 2, size, b)) % (1 << size)


def lower_forms(d):
    """One linear form per integer b² + 2^(m-d) n at cutoff M/2^d."""
    assert 0 <= d <= 3
    scale = 1 << d
    size = 8 * scale + 1
    positive = Counter()
    constant = 0
    for a in range(1, 16, 2):
        inverse = inverse_h(a, size)
        for b in offsets(a, size):
            for k in monomials(series(inverse, a, b, size)):
                for h in range(max(1, (8 * k + scale - 1) // scale), 65):
                    n = h * scale - 8 * k
                    if n > 0:
                        positive[b, n] ^= RAW[a, h]
                    elif len(square_points(b * b)) % 2:
                        constant ^= RAW[a, h]
    return positive, constant


def upper_examples():
    for d, expected in enumerate((2, 8, 24, 116)):
        low, c = lower_forms(d)
        high = low.copy()
        for (a, h), bit in RAW.items():
            high[a, h << d] ^= bit
        labels = [key for key, row in high.items() if parity(TWELVE & row)]
        assert len(labels) == expected
        pending = [(b, n >> d) for b, n in labels if not raw_zero(b, n >> d)]
        print(
            "Twelve, B, labels, constant, open",
            1 << d,
            len(labels),
            parity(c & TWELVE),
            len(pending),
        )
    assert not parity(c & FOUR)
    assert all(
        raw_zero(a, h)
        for (a, h), bit in RAW.items()
        if FOUR & bit and (a, h) != (1, 29)
    )
    shifted = sorted((b, n // 8) for (b, n), row in high.items() if parity(FOUR & row))
    assert len(shifted) == 14 and all(raw_zero(*key) for key in shifted)
    print("Four, certified upper labels in original exponent", shifted)


def arithmetic():
    forms, constant = lower_forms(3)
    reduced = Counter()
    for (b, n), row in forms.items():
        assert n % 8 == 0
        a, h = primitive(b, n // 8)
        assert b // a <= 8
        reduced[a, h] ^= row
    equations = {}
    target = reduced[1, 29]
    impose(
        equations,
        (row for key, row in reduced.items() if key != (1, 29) and not raw_zero(*key)),
    )
    assert len(equations) == 276 and reduce_row(equations, target)
    return forms, reduced, constant, target, equations


def choose(target, equations):
    """Use all 23 grouped input rows, including the full i=0 interval."""
    value = raw_table()
    regular, _ = groups()
    costs = radix_rows(2048)

    @cache
    def response(n, q, k, e, d):
        if n == 0:
            return value(q, k, e, d)
        return combine(response(n - 1, *state) for state in children(q, k, e, d))

    @cache
    def column(shift):
        return tuple(
            combine(response(6, q, k, e, d + shift) for q, k, e, d in group)
            for group in regular
        )

    for weight in range(71):
        if weight == 70:
            assert len(equations) == 508
            mask = select(equations, target)
            assert mask == SOLUTION
        for u in range(weight + 1):
            i = weight - u
            rows = [column(2 * v + i) for v in monomials(costs(u)) if 2 * v + i <= 4096]
            impose(equations, (combine(values) for values in zip(*rows, strict=True)))
    assert not reduce_row(equations, target)
    print("Rank including the next layer", len(equations))
    costs.cache_clear()
    column.cache_clear()
    response.cache_clear()
    return mask


def check_selected():
    forms, reduced, constant, target, equations = arithmetic()
    mask = choose(target, equations)
    assert mask.bit_count() == 202 and not parity(constant & mask)
    labels = [key for key, row in reduced.items() if parity(row & mask)]
    assert len(labels) == 458 and [k for k in labels if not raw_zero(*k)] == [(1, 29)]
    assert sum(parity(row & mask) for row in forms.values()) == 484
    empty = sum(
        h == 2 * isqrt(h // 2) ** 2 for (a, h), bit in RAW.items() if mask & bit
    )
    assert empty == 12
    print("Terms, reduced labels, empty terms", mask.bit_count(), len(labels), empty)
    print("Mask", hex(mask))

    # Separate Laurent expansion, upper digit recursion and signed-carry propagation.
    costs = upper_costs(2048)
    rows = direct(mask, 64)
    for positive in (False, True):
        packed = pack_inputs(rows, costs, 70, positive)
        assert not any(lift(packed, 0, 6).values())
    print("Vanishing signed profile checks", 70 * 71 // 2 * 18 * 82)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert len(set(PRIMES)) == 383 and all(fmpz(p).is_prime() for p in PRIMES)
    upper_examples()
    check_selected()
    print("CPU seconds", round(process_time() - start, 4))
