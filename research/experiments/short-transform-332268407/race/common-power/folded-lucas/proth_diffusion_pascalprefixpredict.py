"""Bounds on substituting predictions based on visible intervals and residues."""

from itertools import product
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_pascalprefix import WIDTHS
from proth_diffusion_pascalshared import LIMIT, SHARED_BITS, STEP_BITS, M, S


def estimate():
    """Round the analytic bounds outwards using Arb."""
    log2 = arb(2).log()
    upper = 1 / (arb(".033746") * (M + 1) * log2)
    lower = 1 / (arb(".033751") * (M + 27) * log2)
    p = upper * (1 + arb(1) / LIMIT) ** 300
    assert S + SHARED_BITS + 24_197_142 + 7200 < M
    assert 300 * (LIMIT.bit_length() - 1) == 7200
    # Cauchy error across <=2^23 labels; rounding covers all allowed moduli.
    exponent = 81 + (M + 27 - SHARED_BITS) // 2 - STEP_BITS
    assert exponent == -3694 and sum(WIDTHS) < 2**23
    assert STEP_BITS - 1 - 3600 - 2 * 7200 > 100_000_000
    tiny = arb(2) ** -69
    assert (
        sum(WIDTHS) * (arb(2) ** (1 + 3600 + exponent) + arb(2) ** -100_000_000) < tiny
    )
    assert (2**21) * p + tiny < arb(".269899")
    assert 3885082 * p + tiny < arb(".5") < 3885083 * p
    print(
        "Single output, 14 outputs, 21 hidden bits, necessary list threshold",
        p + tiny,
        14 * p + tiny,
        (1 << 21) * p + tiny,
        (arb(".5") - tiny) / p,
    )
    size = WIDTHS[0]
    mean = size * lower - size * (size - 1) * upper**2
    occupied = size * p
    assert arb(".5") < occupied < 1
    false = 1 / (arb(".033746") * (M + 1 - 100) * log2 * LIMIT) + arb(2) ** -50
    lost = size * (arb.pi() * arb(".955") / (3 * 2**30) + false)
    mismatch = mean * (1 / occupied - 1) - lost - 3 * tiny
    assert mismatch > arb(".2078136")
    print(
        "Odd-prime mean floor, conditional cap, mismatch floor",
        mean,
        occupied,
        mismatch,
    )


def progression_checks():
    """Check uneven cells, nonunits, and the weighted deviation by integer counts."""
    wheel = 5
    factor = wheel << 7
    classes = 4
    jump = 64
    tests = cells = nonunits = uneven = 0
    for slope, position, high, modulus in product(
        (0, 1, 3), range(4), (0, 1, 2), (1, 2, 3, 5, 7, 9, 11)
    ):
        width = jump >> (high + 1)
        period = 3 * factor * classes * modulus
        length = (width + modulus - 1) // modulus
        for left in range(jump // 2, jump, width):
            base = 1 + factor * (1 + 3 * classes * (left + position * (jump + slope)))
            residues = set()
            counts = []
            for e, r in product(range(classes), range(modulus)):
                start = base + 3 * factor * (e + classes * r)
                residue = start % period
                assert residue not in residues
                residues.add(residue)
                numbers = [
                    1
                    + factor
                    * (1 + 3 * e + 3 * classes * (y + position * (jump + slope)))
                    for y in range(left + r, left + width, modulus)
                ]
                extended = list(range(start, base + length * period, period))
                assert extended[: len(numbers)] == numbers and len(extended) == length
                marks = sum(int(fmpz(n).is_prime()) for n in numbers)
                longer = sum(int(fmpz(n).is_prime()) for n in extended)
                if fmpz(residue).gcd(period) > 1:
                    assert not longer
                    nonunits += 1
                counts.append((len(numbers), marks, longer))
                cells += 1
            assert sum(n for n, _, _ in counts) == classes * width
            # Test the inequality with a comparison rate of 1/5.
            excess = sum(max(0, 5 * marks - n) for n, marks, _ in counts)
            error2 = sum((5 * longer - length) ** 2 for _, _, longer in counts)
            padding = classes * (modulus * length - width)
            assert max(0, excess - padding) ** 2 <= classes * modulus * error2
            tests += 1
            uneven += int(padding > 0)
    print(
        "Intervals, residue cells, nonunit cells, uneven intervals",
        tests,
        cells,
        nonunits,
        uneven,
    )


def transcript_checks():
    """Group simulated adaptive transcripts, allowing moduli to depend on previous replies."""
    jump = 64
    begins = range(jump // 2, jump)
    size = 4
    rows = [
        [bool(fmpz(1 + 640 * (1 + 3 * (y + i * jump))).is_prime()) for i in range(size)]
        for y in begins
    ]
    scenarios = incidences = duplicates = 0
    for first, second, third in product((2, 3, 4), (2, 3, 5), (3, 4, 5)):
        moduli = set()
        classes = set()
        unions = [set() for _ in begins]
        for index, y in enumerate(begins):
            for answer in (0, 1):
                # One arbitrary hidden reply determines the second observation.
                observed = y % first
                next_mod = second if (observed + answer) % 2 else third
                modulus = first * next_mod
                moduli.add(modulus)
                selected = (observed + y % next_mod + answer) % size
                key = (selected, modulus, y % modulus)
                duplicates += int(key in classes)
                classes.add(key)
                unions[index].add(selected)
        # The code uses the product as a common multiple, even for noncoprime moduli.
        total = best = 0
        for index, y in enumerate(begins):
            predicted = {i for i, q, r in classes if y % q == r}
            assert predicted == unions[index] and len(predicted) <= 2
            total += sum(rows[index][i] for i in predicted)
            best += int(any(rows[index][i] for i in predicted))
            incidences += len(predicted)
        # Charge the comparison rate once per simulated output, deduplicating each
        # congruence before paying its positive discrepancy.
        multiplicity = sum(sum(y % q == r for y in begins) for _, q, r in classes)
        assert multiplicity <= 2 * len(begins)
        excess = 0
        for q in moduli:
            for r, i in product(range(q), range(size)):
                delta = sum(
                    5 * row[i] - 1
                    for y, row in zip(begins, rows, strict=True)
                    if y % q == r
                )
                excess += max(0, delta)
        assert best <= total and 5 * total <= multiplicity + excess
        scenarios += 1
    print(
        "Adaptive scenarios, candidate incidences, duplicate cells",
        scenarios,
        incidences,
        duplicates,
    )


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    estimate()
    progression_checks()
    transcript_checks()
    print("CPU", process_time() - start)
