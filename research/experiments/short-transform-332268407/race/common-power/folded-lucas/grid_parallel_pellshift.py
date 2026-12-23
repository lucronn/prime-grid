"""Verify contiguous prime windows, including nondivisors of the shared numerator."""

from math import comb

from flint import ctx, fmpq, fmpq_poly, fmpz

from grid_parallel_pellfirst import B, S, numerator
from grid_parallel_pellmoment import nearest

WINDOW_BITS = 64
COUNT_BITS = 60
WORD_BITS = 2 * COUNT_BITS + WINDOW_BITS


def target():
    """Check the full-size inequalities with exponents and small residues."""
    assert S % 2 == B % 2 == 0 and S < B
    assert WINDOW_BITS < 2 * S - B == 44_116_102
    assert S - 2 >= WORD_BITS
    assert numerator(3) == 2 and numerator(7) == 1
    allowed = [j for j in range(1, 85) if j % 12 == 5 and j % 7 in range(1, 6)]
    assert len(allowed) == 5
    limit = 1 << WINDOW_BITS
    count_bound = len(allowed) * ((limit + 83) // 84)
    assert count_bound < 1 << COUNT_BITS
    assert count_bound * limit < 1 << (COUNT_BITS + WINDOW_BITS)

    lower_bits = B + S - WINDOW_BITS
    assert lower_bits == 332_192_812
    assert lower_bits - WORD_BITS == 332_192_628
    print("Full window residues mod 84, count bound", allowed, count_bound)
    print(
        "Word bits, 2-adic precision available, correction below 2^",
        WORD_BITS,
        S - 2,
        WORD_BITS - lower_bits,
    )


def mod_power_of_two(value, bits):
    modulus = 1 << bits
    return (int(value.numerator) * pow(int(value.denominator), -1, modulus)) % modulus


def duplication():
    for n in range(2, 81, 2):
        terms = sum(comb(n, i) * (1 << i) * fmpq.bernoulli(i) for i in range(n))
        assert terms == 2 * (1 - (1 << n)) * fmpq.bernoulli(n)


def verify_window(b, s, start, stop, value):
    """Independently classify the reduced labels and compare ordinary roundings."""
    radix = 1 << s
    odd_part = (1 << b) + 1
    step = radix * odd_part
    assert 0 <= start < stop < min(radix, 1 << (2 * s - b))
    hits = [
        j
        for j in range(start + 1, stop + 1)
        if odd_part % j == 0 and fmpz(1 + step // j).is_prime()
    ]
    tail = sum((fmpq(1, 1 + step // j) for j in hits), fmpq(0))
    assert (value - tail).denominator == 1 and tail < fmpq(1, 2)
    assert mod_power_of_two(value, s - 2) == 0
    count = -nearest(value) % (radix // 4)
    address_sum = nearest(step * value) % radix
    assert sum(hits) - step * tail < fmpq(1, 2)
    assert count == len(hits) and address_sum == sum(hits)
    print("b, s, window (start, stop], count, address sum", b, s, start, stop, count, address_sum)

    if (b, s) == (2, 8):
        # The small grid has one possible address, so one low bit suffices for the count.
        assert len(hits) < 2 and 2 * sum(hits) + len(hits) < radix // 4
        assert 2 * (sum(hits) - step * tail) + tail < fmpq(1, 2)
        word = nearest((2 * step - 1) * value) % (radix // 4)
        assert divmod(word, 2) == (sum(hits), len(hits))
        print("Six-bit packed result", word)


def exact_controls(b, s, endpoints, use_polynomial=True):
    """Compare Faulhaber's endpoints to direct sums for all pairs of the given endpoints."""
    step = ((1 << b) + 1) << s
    delta = fmpq.bernoulli(step // 2) - fmpq.bernoulli(step)
    assert mod_power_of_two(delta, s - 2) == 0
    powers = [fmpz(0)]
    for j in range(1, endpoints[-1] + 1):
        powers.append(powers[-1] + fmpz(step + j) ** step)
    if use_polynomial:
        polynomial = fmpq_poly.bernoulli_poly(step + 1)
        at = {j: polynomial(step + j + 1) for j in endpoints}

    for i, start in enumerate(endpoints):
        for stop in endpoints[i + 1 :]:
            total = powers[stop] - powers[start]
            if use_polynomial:
                assert (at[stop] - at[start]) / (step + 1) == total
            value = delta * (stop - start - total)
            verify_window(b, s, start, stop, value)


def outside_window():
    """At b=6, s=4, a shift beyond the sufficient bound admits a spurious pole."""
    step = (1 + 2**6) * 2**4
    j = 14
    assert 65 % j and (step + j) % 17 == 0
    delta = fmpq.bernoulli(step // 2) - fmpq.bernoulli(step)
    value = delta * (1 - fmpz(step + j) ** step)
    assert (value - fmpq(1, 17)).denominator == 1
    print("Outside the bound, shift and extra pole", j, 17)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.threads = 1
    target()
    duplication()
    exact_controls(2, 4, (0, 4, 5))
    exact_controls(2, 6, (0, 5))
    exact_controls(6, 4, (0, 3))
    exact_controls(2, 8, (0, 4, 5, 8))
    # Use direct powers for this two-hit control to avoid forming a degree-16,641 polynomial.
    exact_controls(6, 8, (0, 5, 64, 65), use_polynomial=False)
    outside_window()
