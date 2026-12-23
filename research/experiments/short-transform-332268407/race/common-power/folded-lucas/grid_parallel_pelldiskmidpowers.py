"""Read a fixed quadratic row by power sums of its binary column addresses."""

from fractions import Fraction
from itertools import combinations
from math import gcd
from random import Random
from time import process_time

from flint import ctx, fmpz, fq_default_ctx, fq_default_poly_ctx

from grid_parallel_pelldiskmid import square_rate
from grid_parallel_pelldiskmidnine import SIZE, Q, label, sparse_pairs
from grid_parallel_pellproject import decode, word


def tag(field, column):
    """Use the address bits themselves as coordinates in a polynomial basis."""
    assert 0 <= column < 1 << field.degree()
    return field([(column >> i) & 1 for i in range(column.bit_length())])


def readings(columns, field, capacity):
    points = [tag(field, j) for j in columns]
    return tuple(
        sum((point**m for point in points), field.zero())
        for m in range(1, 2 * capacity, 2)
    )


def recover(odd, field):
    """Recover a sparse set from the first 2k powers by rational reconstruction."""
    capacity = len(odd)
    powers = [field.zero()]
    for n in range(1, 2 * capacity + 1):
        powers.append(odd[n // 2] if n % 2 else powers[n // 2] ** 2)
    polynomials = fq_default_poly_ctx(field)
    first, second = polynomials.gen() ** (2 * capacity), polynomials(powers[1:])
    left, right = polynomials.zero(), polynomials.one()
    while second.degree() >= capacity:
        quotient, remainder = divmod(first, second)
        first, second = second, remainder
        left, right = right, left - quotient * right
    if right.degree() > capacity or right[0] == 0:
        raise ValueError("Invalid power sums")
    support = sorted(word(v) for v, _ in right.reverse().roots())
    if (
        len(support) != right.degree()
        or 0 in support
        or readings(support, field, capacity) != odd
    ):
        raise ValueError("Readings do not give a consistent support in the field")
    return support


def propose(odd, field, flags, rng):
    """Choose one trial survivor after checking the decoded address range."""
    size = len(flags)
    try:
        positions = recover(odd, field)
    except ValueError:
        return None
    if any(p < size or p >= 2 * size for p in positions):
        return None
    eligible = [p - size for p in positions if flags[p - size]]
    return rng.choice(eligible) if eligible else None


def weight(q, j, period):
    """Compute (N_0-N_j)/64 modulo an odd period, including large q."""
    t = pow(2, q // 2, period)
    return pow(2, q - 3, period) * (j * (2 * t - 5 - 25 * j) // 2) % period


def masks_at(q, width, split, field, point, capacity):
    """Evaluate all fixed address masks at one nonzero point by convolution."""
    assert 1 <= split < width < field.degree() and point != 0
    half = 1 << split
    blocks = 1 << (width - split)
    size = half * blocks
    period = int(field.order()) - 1
    polynomials = fq_default_poly_ctx(field)
    cross = -25 * half * pow(2, q - 4, period) % period
    kernel = polynomials(
        [point ** (-cross * d * d % period) for d in range(1 - half, blocks)]
    )
    low = [tag(field, u) for u in range(half)]
    high = [tag(field, size + half * v) for v in range(blocks)]
    left = [
        point ** ((weight(q, u, period) + cross * u**2) % period) for u in range(half)
    ]
    right = [
        point ** ((weight(q, half * v, period) + cross * v**2) % period)
        for v in range(blocks)
    ]
    answers = [field.zero() for _ in range(capacity)]
    for d in range(2 * capacity):
        row = (polynomials(left) * kernel).coeffs()
        multiplied = [row[v + half - 1] * right[v] for v in range(blocks)]
        for number, i in enumerate(range(1, 2 * capacity, 2)):
            if d & i != d:
                continue
            if i == d:
                answers[number] += sum(multiplied, field.zero())
            else:
                answers[number] += sum(
                    (
                        value * h ** (i - d)
                        for value, h in zip(multiplied, high, strict=True)
                    ),
                    field.zero(),
                )
        left = [x * y for x, y in zip(left, low, strict=True)]
    return tuple(answers)


def direct_masks(q, width, field, point, capacity):
    period = int(field.order()) - 1
    size = 1 << width
    answers = [field.zero() for _ in range(capacity)]
    t = 1 << (q // 2)
    for j in range(size):
        value = tag(field, size + j)
        shift = (label(t, 0) - label(t, j)) // 64
        term = point ** (shift % period)
        for k in range(capacity):
            answers[k] += term * value ** (2 * k + 1)
    return tuple(answers)


def projection(q, width, field, capacity, wheel):
    """Multiply the weighted shift polynomial by signed square rows over the field."""
    size = 1 << width
    t = 1 << (q // 2)
    radius = 1 << (q - 6)
    center = (label(t, 0) - 129) // 64
    horizontal = [16 * u * u + 11 * u for u in range(-radius, radius)]
    reflected = {center - 2 * v * v - v for v in range(-4 * radius, 4 * radius)}
    valid = [j for j in range(size) if gcd(label(t, j), wheel) == 1]
    blocks = []
    for j in valid:
        delta = (1 << (q - 3)) * (j * (2 * t - 5 - 25 * j) // 2)
        blocks.append((tag(field, size + j), [delta + g for g in horizontal]))
    output = []
    for i in range(1, 2 * capacity, 2):
        coefficients = {}
        for value, exponents in blocks:
            factor = value**i
            for e in exponents:
                coefficients[e] = coefficients.get(e, field.zero()) + factor
        output.append(
            sum((v for e, v in coefficients.items() if e in reflected), field.zero())
        )
    return tuple(output)


def controls(field):
    # At capacity three compare to a separate closed-form implementation.
    small = fq_default_ctx(2, 4, "a")
    checked = 0
    for n in range(4):
        for columns in combinations(range(1, 16), n):
            measured = readings(columns, small, 3)
            assert recover(measured, small) == list(columns)
            assert sorted(map(word, decode(measured, small))) == list(columns)
            checked += 1
    print("Small supports, two decoders", checked)
    rng = Random(20261219)
    total = 0
    for capacity in (6, 7, 11):
        for size in range(capacity + 1):
            for _ in range(8):
                positions = sorted(rng.sample(range(SIZE, 2 * SIZE), size))
                assert recover(readings(positions, field, capacity), field) == positions
                total += 1
    print("Synthetic prize-width supports", total)
    assert recover(readings(range(SIZE, SIZE + 15), field, 7), field) == [SIZE + 15]
    assert propose(readings([7], field, 6), field, [True] * 8, rng) is None
    assert propose(readings([8], field, 6), field, [False] * 8, rng) is None
    assert (
        propose(readings([8, 9], field, 6), field, [False, True] + [False] * 6, rng)
        == 1
    )
    # Include three actual false hits, two removed by the period-five mask.
    numbers = [label(2048, j) for j in range(96)]
    raw, primitive = sparse_pairs(22, numbers)
    assert [j for j, bit in enumerate(raw) if bit and not primitive[j]] == [3, 66, 78]
    for capacity, wheel in ((6, 1105), (7, 5), (11, 1)):
        for start in range(0, 96, 16):
            points = [
                j + SIZE
                for j in range(start, start + 16)
                if raw[j] and gcd(numbers[j], wheel) == 1
            ]
            assert len(points) <= capacity
            assert recover(readings(points, field, capacity), field) == points
    for q, width in ((14, 3), (16, 4)):
        size = 1 << width
        numbers = [label(1 << (q // 2), j) for j in range(size)]
        raw, primitive = sparse_pairs(q, numbers)
        assert primitive.tolist() == [int(fmpz(n).is_prime()) for n in numbers]
        for capacity, wheel in ((6, 1105), (7, 5), (11, 1)):
            sums = projection(q, width, field, capacity, wheel)
            positions = [
                j + size for j, n in enumerate(numbers) if raw[j] and gcd(n, wheel) == 1
            ]
            assert readings(positions, field, capacity) == sums
            assert recover(sums, field) == positions
            chosen = propose(sums, field, [gcd(n, 30) == 1 for n in numbers], rng)
            assert chosen is not None
            n = numbers[chosen]
            assert pow(2, 5 * (n - 1) // 4, n) == n - 1
            print("q, wheel, recovered", q, wheel, [p - size for p in positions])
    for q, width, split in ((14, 5, 3), (16, 10, 4), (22, 12, 6)):
        fast = masks_at(q, width, split, field, field.gen(), 11)
        assert fast == direct_masks(q, width, field, field.gen(), 11)


def model():
    """A two-moment estimate including the cost of overrunning the decoder."""
    trials = 15_252_215
    squares = Fraction(29_986_419, 10**9)
    assert 2 * square_rate() * trials < squares
    low = Fraction(110 * trials, 10**9)
    high = Fraction(180 * trials, 10**9)
    for capacity, extras in ((11, 1_109_234), (7, 498_280), (6, 189_209), (6, 0)):
        cost = max(Fraction(x * (7 - x), 12 * (capacity + 1 - x)) for x in range(1, 7))
        false = max(Fraction(1, 4), cost)
        for x in range(1, 7):
            for f in range(capacity + 1 - x):
                assert Fraction(x, x + f) >= Fraction(x * (7 - x), 12) - false * f
        bounds = [
            mu * (6 - Fraction(13, 10) * mu) / 12
            - false * squares
            - cost * Fraction(182 * extras, 10**9)
            for mu in (low, high)
        ]
        assert min(bounds) > Fraction(1, 2)
        print(
            "Capacity, extras, charges, endpoint bounds",
            capacity,
            extras,
            false,
            cost,
            list(map(float, bounds)),
        )


def prize(field):
    assert field.modulus().coeffs() == [1, 0, 1] + [0] * 26 + [1]
    assert 5 * 13 * 17 == 1105
    # The counts for s exactly 5, 13 and 17 already imply these upper bounds.
    assert 1_109_234 - 610_954 == 498_280
    assert 498_280 - 196_471 - 112_600 == 189_209
    start = process_time()
    answers = masks_at(Q, 27, 13, field, field.gen(), 11)
    print("Full shift masks at the generator", list(map(word, answers)))
    stop = process_time()
    assert masks_at(Q, 27, 14, field, field.gen(), 11) == answers
    print("CPU seconds, splits 13 and 14", stop - start, process_time() - stop)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    field = fq_default_ctx(2, 29, "a")
    controls(field)
    model()
    prize(field)
