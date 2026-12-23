"""Global inverse treatment bounds with nonuniform intermediate radii."""

from fractions import Fraction
from math import ceil

from gfn_discovery_parity_check import output_limit
from gfn_discovery_phase_folds import K, LIMIT, Q, R, alternating, biased, weighted
from gfn_floor_masks import verify_pairing
from gfn_half_fold_check import folded_bound, raw_bounds
from structure import progression_primes


DEPTH = 18
GATES = 1 << (DEPTH-1)
WARP_SCALE = Fraction(11*8, 32)


def endpoints(q):
    """Use the actual eight row bounds of the terminal and the existing carry cap."""
    folded = folded_bound(alternating(q)[-1], q)
    raw = raw_bounds(q, folded, 0xff)
    joins = [x+folded_bound(x, q) for x in raw]
    assert len(joins) == 8 and max(joins) < LIMIT
    return joins, output_limit(q)


def alternating_inverse(q):
    """Replay alternating folds from the two-same-type join to the carry."""
    joins, cap = endpoints(q)
    pad = max(q-K, 2*(K-q))
    assert (max(joins)*(q//2)+R-1)//R <= (q+3)//4
    # After correcting depth 17, depth 16 can see two identical arm types.
    radius = q+2*max(pad, (q+3)//4)
    folds = 1
    for depth in range(16, 0, -1):
        assert radius < LIMIT
        fold = depth % 2 == 0
        radius = biased(q, radius, radius, fold)
        folds += int(fold)
    assert radius < LIMIT and weighted(q, radius) <= cap
    # The last plain arm rounds at K without adding K/2 to a signed sum.
    for shift in range(-2, 3):
        low = max(-radius, shift*K-K//2)
        high = min(radius, shift*K+K//2-1)
        if low <= high:
            assert max(abs(low-shift*q), abs(high-shift*q)) <= cap
    return folds+1


def capacity(plain):
    """Sharp skip count in the aggregate relaxation with one or two plain arms.

    s_i <= plain*(GATES-s_{i+1}), and s_1 <= GATES. A positive
    combination cancels all slack variables at the optimum.
    """
    skips = [GATES]
    dual = [Fraction(1)]
    for _ in range(15):
        assert skips[-1] % plain == 0
        skips.append(GATES-skips[-1]//plain)
        dual.append(1-dual[-1]/plain)
    assert min(dual) >= 0
    # Start at s_16, eliminate s_15, ..., s_2, then use s_1 <= GATES.
    assert all(dual[i-1]/plain+dual[i] == 1 for i in range(1, 16))
    assert sum(skips) == sum(dual)*GATES
    return sum(skips)


def main():
    half = Q//2
    joins, cap = endpoints(Q)
    assert 4*half >= LIMIT and cap < 2*half
    assert min(joins) >= LIMIT-half
    print("Depth 17 min/max, skip threshold, carry cap", min(joins), max(joins), LIMIT-half, cap)

    checks = verify_pairing()
    fields = [q for q in progression_primes(1 << 19, Q) if q >= 810_024_961]
    assert len(fields) == 64 and Q in fields
    assert all(alternating_inverse(q) == 10 for q in fields)
    print("Orientation checks, fields", checks, len(fields))

    ordinary = DEPTH*GATES
    skipped = capacity(1)
    folds = ordinary-skipped
    assert folds == 10*GATES
    price = 3*ordinary+2*folds
    print("One product per gate, skips, folds, treatments", skipped, folds, ordinary+folds)
    print("Warp folds and price per square", WARP_SCALE*folds, WARP_SCALE*price)

    # Reuse the packet and rectangle inequalities from gfn_discovery_phase_floor.
    packets = Fraction(30, 16)+2*Fraction(44, 32)+2*Fraction(16, 16)
    rectangles = Fraction(1, 32)+sum(Fraction(DEPTH//r+1, 2**(r+1))
                                    for r in range(5, DEPTH+1))
    products = ceil((packets+rectangles)*(2*GATES))
    assert products == 1_775_359
    skipped = capacity(2)
    treatments = 2*ordinary-skipped
    lower = products+2*treatments
    print("Arbitrary arms, skip ceiling, treatment and price floors", skipped, treatments, lower)
    print("Ideal warp price floor, maximum percentage cut", WARP_SCALE*lower, 100*(price-lower)/price)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable range and capacity checks")
    main()
