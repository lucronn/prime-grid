"""Conditional selection from the full disk mark vector and the proof budget."""

from fractions import Fraction
from math import comb

from grid_parallel_pelldiskodds import CLEAN, LOW, SQUARE_PART, large_square_tail
from grid_parallel_pelldiskproof import BITS, SHIFT
from suffix import schedule

START = CLEAN * LOW
SPLIT = Fraction(4, 3)


def selection_bounds(tolerance):
    """Quartic endpoints and the increasing second-moment bound at the split."""
    lower = 1 - tolerance
    upper = 1 + tolerance

    def quartic(mean):
        return mean - upper * mean**2 / 2 + 3 * lower * mean**3 / 20 - upper * mean**4 / 40

    return quartic(START), quartic(SPLIT), SPLIT / (1 + upper * SPLIT)


def check_selection():
    # Agreement at five values proves the polynomial identity through degree four.
    for n in range(5):
        product = (n - 1) * (n - 2) * (n - 4) * (n - 5)
        assert 40 - product == 40 * (n - comb(n, 2)) + 36 * comb(n, 3) - 24 * comb(n, 4)

    assert START == Fraction(91_678_477, 10**8) < SPLIT
    allowance = large_square_tail() * CLEAN / SQUARE_PART
    assert allowance <= Fraction(8_192_877, 10**9)
    print("Large-square allowance", float(allowance))
    for per_mille in (100, 150, 155, 160):
        bounds = selection_bounds(Fraction(per_mille, 1000))
        floor = min(bounds) - allowance
        if per_mille == 150:
            assert Fraction(5032432, 10**7) <= floor < Fraction(5032433, 10**7)
        assert (floor > Fraction(1, 2)) == (per_mille <= 155)
        print("Tolerance %, three bounds after squares", per_mille / 10)
        print(*(float(bound - allowance) for bound in bounds))


def check_proof_budget():
    order, rounds = schedule(SHIFT, BITS)
    h = 4 * order - SHIFT
    assert SHIFT % 3 == 1 and 0 <= h <= order
    assert h >= 6 + (2 * rounds + 1) * BITS
    assert rounds * (h - 1 - 2 * BITS) >= SHIFT - 3 * order + BITS + 2
    prefix = SHIFT + BITS - order - 1
    check = order - 1
    assert (prefix, check) == (244_332_156, 87_860_680)
    print("Witness generation and independent check updates", prefix, check)
    for label, updates in (("Handoff", prefix + check), ("Repeated suffix", prefix + 2 * check)):
        milliseconds = Fraction(365 * 86_400 * 1000, updates)
        print(label, "updates and ms/update with zero selection cost", updates, float(milliseconds))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    check_selection()
    check_proof_budget()
