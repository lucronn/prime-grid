"""Check the free-neighbor probability bound on two residue models."""
from collections import Counter
from fractions import Fraction
from math import prod

from flint import arb, ctx

from grid_crosshair import MAX_STEP, WIDTH
from grid_joint_diagonals import UPPER
from grid_scalar_double import SIZE
from grid_strip_holdout import small_primes
from proth_interval_budget import SLOTS, mertens


POPULATION = 9_595_470
FULL = WIDTH**2
SLOTS_PER_MASK = (9, 1+8*(MAX_STEP//2), FULL)


def small_check(order):
    """Compute every final dark-pixel pattern by exact integer counting."""
    cells = [(k, d) for k in (1, 4, 7) for d in (-2, 0, 2)]
    primes = [q for q in small_primes(59) if q > 11]
    assert all(0 < abs(k*(1+d)-j) < 11**2 for k in (1, 4, 7)
               for j, d in cells if (j, d) != (k, 0))
    patterns = Counter({0: 1})
    for q in primes:
        masks = Counter()
        residues = {pow(i, order, q) for i in range(1, q)}
        assert len(residues) == (q-1)//order
        for base in residues:
            index = sum(1 << j for j, (k, d) in enumerate(cells)
                        if (k*base+1+d) % q == 0)
            masks[index] += 1
        updated = Counter()
        for strikes, ways in patterns.items():
            for mask, count in masks.items():
                updated[strikes | mask] += count*ways
        patterns = updated
    total = sum(patterns.values())
    assert total == prod((q-1)//order for q in primes)
    cap = prod(Fraction(q-1, q-1-order) for q in primes[:len(cells)-1])
    highest = Fraction(0)
    for j, (_, d) in enumerate(cells):
        if d:
            continue
        bit = 1 << j
        prior = Fraction(sum(v for key, v in patterns.items() if not key & bit), total)
        for mask, count in patterns.items():
            if mask & bit:
                continue
            conditional = Fraction(count, count+patterns[mask | bit])
            highest = max(highest, conditional/prior)
    assert 1 < highest <= cap
    print("Toy model", order, total, "assignments", len(patterns), "patterns, max lift, bound",
          float(highest), float(cap))


def ceiling(slots, order):
    # One witness per dark observation, at most one conflict per bright one.
    f = slots*POPULATION
    z = UPPER
    assert 3*SIZE*(FULL//2+2) < z*z
    assert FULL//2+1 < z
    if slots == 9:
        return (arb(order*f)/(z-order)).exp()
    y = 41*f
    # pi(y) > y/log(y), and pi(z) <= z, so [z+1,y] contains at least f primes.
    assert arb(y)/arb(y).log() > z+f
    # The sum of the log corrections to M(y)^order/M(z)^order is < 8/(z-3).
    return (mertens(y, 1)/mertens(z, -1))**order * (arb(8)/(z-3)).exp()


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.prec = 160
    ctx.threads = 1
    assert SLOTS == 13
    rates = (("1.005040", "1.193433", "1.722930"), ("1.010105", "1.424281", "2.968485"))
    for order, bounds in enumerate(rates, 1):
        small_check(order)
        for cells, upper in zip(SLOTS_PER_MASK, bounds):
            ratio = ceiling(cells, order)
            assert 1 < ratio < arb(upper)
            rate = ratio * arb("2e-7")
            threshold = arb("0.5").log()/(1-rate).log()
            minimum = int(threshold.floor().unique_fmpz())
            assert 1-(1-rate)**minimum < arb("0.5")
            print("Cells per label", cells, "multiplier", ratio.str(14),
                  "13 attempts percent upper", (100*SLOTS*rate).str(12),
                  "minimum attempts for half", minimum+1)


if __name__ == "__main__":
    main()
