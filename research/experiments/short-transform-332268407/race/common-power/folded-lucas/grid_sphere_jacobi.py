"""One translated Jacobi coefficient for a quadratic grid of prize-size labels."""

from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx, fq_default_ctx

from grid_sphere_plain import Y, wheel_product
from proth_diffusion_filter import PROOF, SETUP, YEAR
from proth_diffusion_pascalrank import packed

S = 110_730_981
L_BITS = 173_058_918
WIDTH = 7_460_416
LOW = 332_192_839
HIGH = 332_192_867
MOD = 0x480000800009
PERIOD = (1 << 23) + 1


def alphabet():
    polynomial = fmpz_mod_poly_ctx(2)([(MOD >> i) & 1 for i in range(47)])
    assert polynomial.is_irreducible()
    field = fq_default_ctx(modulus=polynomial, var="a")
    alpha = field.gen()
    assert 3 * 2_796_203 == PERIOD and fmpz(2_796_203).is_prime()
    assert alpha**PERIOD == 1 and alpha**3 != 1 and alpha**2_796_203 != 1
    return field


FIELD = alphabet()


def panel(f, length, u, v, width):
    """Return K,H. Each label is K-H(3j+1)^2 with -width/2 <= j < width/2."""
    if not (
        0 <= u < length and 0 <= v < length and 0 < width < PERIOD and not width % 2
    ):
        raise ValueError("Invalid quadratic panel")
    base = 1 + f * (4 * length + 1 + 3 * u)
    step = 3 * f * (length + v)
    return base + step * (3 * width // 2) ** 2, step


def label(top, step, width, index):
    if not 0 <= index < width:
        raise ValueError("Address outside panel")
    t = 3 * (index - width // 2) + 1
    return top - step * (t * t)


def tag(index):
    return FIELD.one() + FIELD.gen() ** (index + 1)


def coefficient(indices):
    answer = FIELD.zero()
    for i in indices:
        answer += tag(i)
    return answer


def decode(answer, width):
    """Find all allowed circle elements z with norm(answer+z)=1, including z=1."""
    if not 0 < width < PERIOD:
        raise ValueError("Need a separate tag for the origin")
    if answer == 0:
        return ()
    # At most two matches. In each block the search runs in increasing address order.
    stride = min(2048, width + 1)
    blocks = 1 + width // stride
    inc = FIELD.gen() ** stride
    dec = inc.frobenius(23)
    a, b = answer.frobenius(23), answer
    norm = packed((a * b).to_list())
    forward = np.empty(blocks, dtype=np.uint64)
    backward = np.empty_like(forward)
    for block in range(blocks):
        forward[block] = packed(a.to_list())
        backward[block] = packed(b.to_list())
        a *= inc
        b *= dec
    hits = []
    for offset in range(stride):
        for block in np.flatnonzero((forward ^ backward) == norm):
            position = int(block) * stride + offset
            if position <= width:
                hits.append(position)
        if len(hits) == 2:
            return tuple(sorted(i - 1 for i in hits if i))
        forward = (forward << 1) ^ ((forward >> 45) * MOD)
        backward = (backward ^ ((backward & 1) * MOD)) >> 1
    return ()


def probability():
    ctx.prec = 145
    two = arb(2)
    logtwo = two.log()
    count, lower, upper = wheel_product()
    n = WIDTH
    mid = 3 * n // 2
    assert 2 * mid < Y and n % 8 == 0 and mid * mid < 1 << 47
    assert 3 * (2 * mid - 1) - 1 > 1 << (LOW - 332_192_816)
    assert 6 * mid**2 + 8 < 1 << (HIGH - 332_192_817)
    assert LOW * logtwo > 100_000_000 * arb(10).log()
    assert HIGH < 3 * S - 1
    assert 3 * (mid**2 - (7 * mid // 8) ** 2) - 1 > 1 << (332_192_859 - 332_192_816)
    assert 2 * (L_BITS - 500) > HIGH
    p = lower / (HIGH * logtwo)
    q = upper / (LOW * logtwo)
    bulk = upper / (332_192_859 * logtwo)
    short = n // 8
    assert (n - 1) * q < 1
    simple = n * p * (1 - (n - 1) * q / 2)
    better = n * p * (1 - (n - 1) * bulk / 2) - p * (q - bulk) * (
        short * (short - 1) // 2
    )
    sigma = 2 * arb("1.25506") / (Y * arb(Y).log()) - arb(count - 1) / Y**2
    debit = n * (sigma * upper / ((LOW - 161) * logtwo) + two**-80)
    floor = better - debit - two**-100
    print("Simple and sorted bounds", simple, better)
    print("Square debit and net selection floor", debit, floor)
    assert floor > arb(".500000034")
    assert 2**44 < (n * (n + 1) // 2 + 1) < 2**45
    print("Seconds for one answer after reserves", YEAR - SETUP - 2 * PROOF)


def controls():
    start = process_time()
    cases = [(), (0,), (WIDTH - 1,), (0, WIDTH - 1), (201, 5_467_891)]
    shift = PERIOD // 3
    cases.extend([(shift - 1, 2 * shift - 1), (271, 271 + shift), (271 + 2 * shift,)])
    for indices in cases:
        answer = coefficient(indices)
        assert decode(answer, WIDTH) == indices
        print("Marked, packed", indices, packed(answer.to_list()))
    # The unshifted tags of these three positions sum to zero.
    assert sum((FIELD.gen() ** (272 + j * shift) for j in range(3)), FIELD.zero()) == 0
    print("Full-width decoder CPU", process_time() - start)


if __name__ == "__main__":
    probability()
    controls()
