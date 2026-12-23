"""Find a Proth label with single-coefficient queries of a fixed binomial transform."""

from collections import Counter
from functools import cache
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_cm import STOP, cm_mask
from proth_diffusion_filter import (
    ELIGIBLE,
    OUTSIDE,
    PROOF,
    SETUP,
    SPECIAL,
    YEAR,
    moment_error,
    square_tail,
)
from proth_diffusion_scalar import monomials, multiply, power
from proth_diffusion_slope import direct
from proth_eta import COUNT, DEPTH, LIMIT

PLANS = ((55, 63, 15, 19, 43, 20, 28, 22), (15, 55, 63, 19, 43, 20, 28, 22))
LOW_BITS = 9
LOW_STEPS = 6
LOCAL_WIDTH = 1 << LOW_BITS
LOCAL_MASK = (1 << LOCAL_WIDTH) - 1
ZERO_BITS = tuple(LOCAL_MASK // (1 + (1 << (1 << i))) for i in range(LOW_BITS))


def shift(width):
    """The residue of 2/3 for a power-of-four address space."""
    assert width >= 4 and width & (width - 1) == 0 and width % 3 == 1
    return (width + 2) // 3


def index(depth, t):
    return (((3 * t + 2) << (2 * depth)) - 2) // 3


def choose_split(bits, count):
    """Find the most balanced coordinate, preferring the lowest on ties."""
    best = 0
    for j, zero in enumerate(ZERO_BITS):
        left = bits & zero
        size = left.bit_count()
        score = min(size, count - size)
        if score > best:
            best = score
            choice = j, left, size
            if 2 * score >= count - 1:
                break
    assert best
    return choice


def losses(bits, count, depth):
    """Unrecoverable singleton addresses if each leaf keeps its lowest entry."""
    # Any nonconstant split takes at least one candidate out of either child.
    if count <= depth + 1:
        return 0
    if not depth:
        return count - 1
    _, left, size = choose_split(bits, count)
    return losses(left, size, depth - 1) + losses(bits ^ left, count - size, depth - 1)


def decode(read, plan, width, block):
    """read(t) returns B[index(r,t)]. block(start) gives a rotated eligibility word."""
    offset = shift(width)
    suffix = width.bit_length() - 7
    assert suffix >= 0
    local = LOW_BITS if suffix >= LOW_BITS else 0

    @cache
    def ask(x):
        return read((x - offset) % width)

    for prefix in plan:
        top = ((prefix + 1) << suffix) - 1
        if not ask(top):
            continue

        def has_zero(j, top=top):
            y = top ^ (1 << j)
            if y < offset <= top:
                return 0
            return ask(y)

        address = top
        for j in monomials(top >> local):
            if has_zero(j + local):
                address ^= 1 << (j + local)
        if local:
            start = address & -LOCAL_WIDTH
            bits = block(start)
            if not bits:
                return None
            for _ in range(LOW_STEPS):
                if bits.bit_count() == 1:
                    break
                j, left, _ = choose_split(bits, bits.bit_count())
                bits = left if has_zero(j) else bits ^ left
            address = start + (bits & -bits).bit_length() - 1
        return (address - offset) % width
    return None


def literal_series(size):
    """Compose the original eta quotient at z/(1+z) by truncated Horner steps."""
    euler = 1
    for n in range(1, isqrt(2 * size) + 1):
        for sign in (-1, 1):
            euler ^= 1 << (n * (3 * n + sign) // 2)
    numerator = sum(1 << (3 * n * (n + 1)) for n in range(isqrt(size // 3) + 1))
    eta = multiply(numerator, power(euler, -1, size), size)
    # Multiplication by z/(1+z) takes prefix XORs after shifting by one.
    mask = (1 << size) - 1
    composed = 0
    for n in reversed(range(size)):
        composed = (composed << 1) & mask
        step = 1
        while step < size:
            composed ^= (composed << step) & mask
            step *= 2
        composed |= (eta >> n) & 1
    exponent = -5 * pow(3, -1, size)
    return multiply(composed, power(3, exponent, size), size)


def group_parity(hits, x, offset):
    return sum(1 for y in hits if (y < offset) == (x < offset) and y & ~x == 0) % 2


def small_controls():
    size = 4096
    series = literal_series(size)
    checks = 0
    for depth in range(5):
        width = size >> (2 * depth)
        offset = shift(width)
        raw = [
            (len(direct(1 + ((3 * t + 2) << (2 * depth + 3)))) & 1)
            for t in range(width)
        ]
        hits = [(t + offset) % width for t, value in enumerate(raw) if value]
        for t in range(width):
            x = (t + offset) % width
            assert series >> index(depth, t) & 1 == group_parity(hits, x, offset)
        checks += width
    print("Composed coefficients against square counts", checks)

    width = 64
    offset = shift(width)
    exponent = 23

    @cache
    def raw_bit(t):
        n = 1 + ((3 * t + 2) << exponent)
        return len(direct(n)) & 1

    calls = []

    def read(t):
        calls.append(t)
        x = (t + offset) % width
        return sum(raw_bit(s) for s in range(t + 1) if (t - s) & ~x == 0) % 2

    candidate = decode(read, PLANS[0], width, None)
    assert candidate == 18
    n = 1 + ((3 * candidate + 2) << exponent)
    assert n == 469_762_049 and fmpz(n).is_prime() and pow(3, (n - 1) // 2, n) == n - 1
    print(
        "Small search: prime, probes, distinct square counts",
        n,
        len(calls),
        raw_bit.cache_info().currsize,
    )


def address_controls(rotated):
    """Exercise the archive decoder on singleton probes and every six-bit prefix."""
    checks = skipped = 0
    maximum = 0
    offset = shift(COUNT)

    def block(start):
        return int.from_bytes(
            rotated[start // 8 : (start + LOCAL_WIDTH) // 8], "little"
        )

    for plan in PLANS:
        required = []
        for i, p in enumerate(plan, 1):
            # High-bit deletions, excluding cached responses and empty restrictions.
            corners = {p ^ (1 << j) for j in monomials(p)}
            extra = sum(q not in plan[:i] and (q >= 21) == (p >= 21) for q in corners)
            required.append(i + extra + 20 - LOW_BITS + LOW_STEPS)
        assert max(required) == 25
        print("Probe ceilings by stopping group", required)
    for prefix in range(64):
        start = prefix << 20
        for delta in (0, 1 << 19, (1 << 20) - LOCAL_WIDTH):
            base = start + delta
            word = block(base)
            for low in monomials(word):
                y = base + low
                if 21 << 20 <= y < offset:
                    continue
                for plan in PLANS:
                    calls = []

                    def read(t, calls=calls, y=y):
                        calls.append(t)
                        return group_parity([y], (t + offset) % COUNT, offset)

                    answer = decode(read, plan, COUNT, block)
                    assert len(calls) == len(set(calls)) <= 25
                    maximum = max(maximum, len(calls))
                    checks += 1
                    if answer != (y - offset) % COUNT:
                        skipped += 1
                        assert losses(word, word.bit_count(), LOW_STEPS)
    assert maximum == 25
    print("Supplied singletons, unrecovered, maximum probes", checks, skipped, maximum)


def archive():
    offset = shift(COUNT)
    bits = int.from_bytes(cm_mask(), "little")
    assert bits.bit_count() == ELIGIBLE
    rotated = (
        ((bits << offset) & ((1 << COUNT) - 1)) | (bits >> (COUNT - offset))
    ).to_bytes(COUNT // 8, "little")
    assert offset >> 20 == 21
    cells = []
    for i in range(64):
        start = i << 17
        word = int.from_bytes(rotated[start : start + (1 << 17)], "little")
        if i == 21:
            word >>= offset - (i << 20)
        cells.append(word.bit_count())
    assert sum(cells) == 4_773_742
    print("Covered labels, omitted labels", sum(cells), ELIGIBLE - sum(cells))
    start = process_time()
    lost = 0
    for i in range(0, len(rotated), LOCAL_WIDTH // 8):
        word = int.from_bytes(rotated[i : i + LOCAL_WIDTH // 8], "little")
        lost += losses(word, word.bit_count(), LOW_STEPS)
    assert lost == 5225
    print("Worst-case lost singletons, CPU", lost, round(process_time() - start, 4))
    address_controls(rotated)
    return cells, lost


def groups(plan, cells):
    """Numbers of eligible labels sharing the same probe membership vector."""
    counts = Counter()
    for p, n in enumerate(cells):
        vector = sum(
            1 << i
            for i, mask in enumerate(plan)
            if (p >= 21) == (mask >= 21) and not p & ~mask
        )
        assert vector
        counts[vector] += n
    return counts


def first_singleton(membership, low, high):
    """Bound zero prior parities and exactly one current hit, for each probe."""
    answers = []
    for j in range(8):
        current = 1 << j
        counts = Counter()
        for v, n in membership.items():
            counts[v % (current * 2)] += n
        # Current count is zero or one. A second current hit exits the event.
        state = [arb(1)] + [arb(0)] * (2 * current - 1)
        for mask, n in counts.items():
            if not mask:
                continue
            if mask & current:
                assert (n - 1) * high < 1 - high
                zero = (1 - high) ** n
                one = n * low * (1 - low) ** (n - 1)
                state = [x * zero for x in state[:current]] + [
                    state[s] * zero + state[s ^ mask] * one
                    for s in range(current, 2 * current)
                ]
            else:
                even = (1 + (1 - 2 * high) ** n) / 2
                odd = (1 - (1 - 2 * low) ** n) / 2
                state = [x * even + state[s ^ mask] * odd for s, x in enumerate(state)]
        answers.append(state[current])
    return answers


def fourier_check(plan, cells, rate):
    """Independent uniform-rate calculation by averaging parity characters."""
    answers = []
    for j, mask in enumerate(plan):
        inside = [(p >= 21) == (mask >= 21) and not p & ~mask for p in range(64)]
        total = sum(n for n, yes in zip(cells, inside) if yes)
        signs = [1] * 64
        result = arb(0)
        for k in range(1 << j):
            if k:
                flip = plan[(k & -k).bit_length() - 1]
                for p in range(64):
                    if (p >= 21) == (flip >= 21) and not p & ~flip:
                        signs[p] *= -1
            signed = sum(n * s for n, s, yes in zip(cells, signs, inside) if yes)
            outside = sum(
                n for n, s, yes in zip(cells, signs, inside) if not yes and s < 0
            )
            result += signed * (1 - 2 * rate) ** outside
        answers.append(result * rate * (1 - rate) ** (total - 1) / (1 << j))
    return answers


def model(cells, lost):
    low, high, other = (arb(n) / 10**9 for n in (182, 183, 151))
    tables = []
    for plan in PLANS:
        membership = groups(plan, cells)
        uniform = first_singleton(membership, low, low)
        for left, right in zip(uniform, fourier_check(plan, cells, low), strict=True):
            assert abs(left - right) < arb("1e-25")
        table = first_singleton(membership, low, high)
        tables.append(table)
        print(
            "First singleton lower bounds", plan, [round(float(x), 10) for x in table]
        )
    first, second = tables
    a = (first[0] + first[1]) / 3
    b = 2 * second[0] / 3
    c = (sum(first[2:]) + 2 * sum(second[1:])) / 3
    z = (1 - other) ** OUTSIDE * (1 - high) ** SPECIAL
    comparison = 2 * (a * b * z).sqrt() + c * z
    error = moment_error((ELIGIBLE + SPECIAL) * high + OUTSIDE * other)
    squares = (ELIGIBLE + SPECIAL) * square_tail(STOP, 34) + OUTSIDE * square_tail(
        LIMIT, 28
    )
    floor = comparison - error - squares - high * lost
    assert floor > arb("0.50461819")
    print("Mixture terms, outside floor", *(float(x) for x in (a, b, c, z)))
    print(
        "Comparison, moment, squares, local loss, conditional floor",
        *(float(x) for x in (comparison, error, squares, high * lost, floor)),
    )
    print(
        "Available seconds, average per coefficient",
        YEAR - SETUP - 2 * PROOF,
        (YEAR - SETUP - 2 * PROOF) / 25,
    )
    assert 2 * DEPTH == 332_192_804
    for p in (55, 15):
        t = (((p + 1) << 20) - 1 - shift(COUNT)) % COUNT
        # The leading coefficient of 2^(2*DEPTH) is (3t+2)/3.
        bits = 2 * DEPTH + t.bit_length()
        assert 3 * (1 << (t.bit_length() - 1)) < 3 * t + 2 < 3 * (1 << t.bit_length())
        print("Opening label and coefficient index bit length", t, bits)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    small_controls()
    model(*archive())
    print("CPU seconds", round(process_time() - start, 4))
