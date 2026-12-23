"""Matched arithmetic prices and disjoint range charges for the two central cores."""

from itertools import combinations
from math import ceil, prod

from flint import arb, ctx, fmpz_mat

from gfn_discovery_odd_189_cost import grid
from gfn_discovery_smooth_quadratic_cost import GROUP, OLD
from gfn_discovery_smooth_twist import PRIMARY
from gfn_discovery_thirteen_binary import BANK, WORD
from gfn_discovery_thirteen_bridge import FIRST_COST, INVERSE, SECOND_COST, stripes
from gfn_discovery_thirteen_corrections import WORDS, correction_bits, determinants, log_bits
from gfn_discovery_thirteen_cuts import capacity, common_floor, fold_floor
from gfn_discovery_thirteen_dictionary import evaluate, units
from gfn_discovery_thirteen_joint import COUNTS
from gfn_discovery_thirteen_price import (
    EARLY_YEARS, F, H, KEYS, K, R, SETUP, comparison, price, witness_price,
)
from gfn_discovery_thirteen_schedule import schedule
from gfn_discovery_thirteen_volume import additional, census, volumes


CONTROL = ("tensor", "separate")
CHEAP = ("eight", "joint")


def fused_bits(maps, hist):
    """Replace only the k=3 strips. The forward butterfly charge is in additional()."""
    short = {key: n for key, n in hist.items() if key[1] != 3}
    tight = volumes()[1]
    gain = additional(maps, short, tight, 1, True)

    q = list(zip(*(evaluate(row) for row in units(4))))
    determinant, rows = max((abs(int(fmpz_mat([list(row) for row in subset]).det())), subset)
                            for subset in combinations(q, 4))
    assert determinant == 3 and max(sum(map(abs, row)) for row in rows) == 3
    volume = (arb(3)/4)**4/determinant**2
    assert volume == arb(9)/256
    # The joint input basis consists of two copies of (2a-b,b) per quartet.
    pair = fmpz_mat([[2, -1], [0, 1]])
    joint = (arb(21)/64)/abs(int(pair.det()))**8
    print("Selected quartet, determinant and caps", rows, determinant, float(volume), float(joint))
    # At each zero axis a row can use its own sector and one positive neighbor.
    size = prod(1+(q-1)//2 for q in GROUP)
    assert size == 16_128
    for i, (_, original) in enumerate(maps):
        old = (2 if i == 0 else 1)*original
        norm = size*(128 if i == 0 else 32)
        assert norm <= old and 4*(1+12*norm) < min(BANK)
        unsplit = -log_bits(volume)/8-log_bits(arb(WORD+6*norm)/(WORD+old))
        # Only four of sixteen dimensions need the larger tensor strips.
        joint_gain = -log_bits(joint)/16
        joint_gain -= 3*log_bits(arb(WORD+3*norm)/(WORD+old))/4
        joint_gain -= log_bits(arb(WORD+12*norm)/(WORD+old))/4
        gain += (unsplit*hist[False, 3]+joint_gain*hist[True, 3])/R
    return gain


def centered_bits(maps, hist):
    """The precore cuts are centered only on k=3. All internal folds are separate."""
    extra = sum(log_bits(arb(WORD+norm)/(p+norm)) for _, norm in maps for p in BANK)
    return extra*(hist[False, 3]+hist[True, 3])/(R*F)


def core_price(mode, fee):
    _, fixed, adds = COUNTS[mode]
    return 3*fixed+.5*adds+fee*schedule(mode).tally["fold"]


def placement_floor(blocks, fee, common):
    """Relax each block independently, with either shared or field-dependent placement."""
    delta = 0
    limits = [3]*F if common else list(map(capacity, BANK))
    for limit in sorted(set(limits)):
        count = limits.count(limit)
        for number, old in zip(blocks, CONTROL):
            choices = []
            for mode, (width, _, _) in COUNTS.items():
                if width != COUNTS[old][0]:
                    continue
                bound = common_floor(mode) if common else fold_floor(mode, limit)
                assert bound <= schedule(mode).tally["fold"]
                choices.append((core_price(mode, 0)+fee*bound, mode))
            minimum, winner = min(choices)
            print("Floor, fee, terms, mode, units", fee, limit, winner, minimum)
            delta += count*number*(minimum-core_price(old, 0))
    return 2*H*delta


def report():
    hist = census()
    blocks = (hist[False, 3]//8, hist[True, 3]//16)
    assert blocks == (16_506, 17_472)
    old = price(2, .5, restore=True)-3*WORDS-(3*F-1)*R
    assert old == 2_519_170_864
    copies = 2*F*H

    def square(modes, fee):
        delta = sum(n*(core_price(mode, fee)-core_price(prior, 0))
                    for n, mode, prior in zip(blocks, modes, CONTROL, strict=True))
        return old+copies*delta

    amount = square(CHEAP, 0)
    assert amount == 2_460_868_984
    print("Original, new, gross saving %, words", old, amount, 100*(1-amount/old), WORDS)
    maps = determinants()
    common = correction_bits(maps, True)
    separate = centered_bits(maps, hist)
    fused = fused_bits(maps, hist)
    print("Common, centered increment, fused increment bits", *map(float, (common, separate, fused)))
    centered_sums = .5+float((common+separate)/log_bits(5))
    fused_sums = float((common+fused)/log_bits(5))
    halo = stripes(1024)[0]*(2*(INVERSE+4*FIRST_COST)+4*SECOND_COST)
    assert halo == 652_596
    centered_charge = .5*WORDS*centered_sums+halo
    fused_charge = .5*WORDS*fused_sums+halo
    print("Centered and fused sums, halo units", centered_sums, fused_sums, halo)
    witness = witness_price()

    def compare(value, dots=False):
        return comparison(2, .5, value, witness, KEYS, KEYS+SETUP, dots)

    def show(label, value):
        fixed, gap, bits, work = compare(value)
        check = grid(work, KEYS+SETUP, K)+(KEYS-1)*EARLY_YEARS
        assert abs(check-OLD-gap) < .001
        print(label, *(round(x, 6) for x in (value, fixed, gap, OLD+gap, bits, compare(value, True)[1])),
              ceil(PRIMARY*80.773/bits))

    print("Prices, fixed gap, optimized gap, total, bits, dot gap, quota proxy")
    show("Gross", amount)
    show("Fused floor", amount+fused_charge)
    show("Centered before folds", amount+centered_charge)
    best = ()
    for fee in (.5, 1.):
        best = tuple(min((mode for mode, counts in COUNTS.items() if counts[0] == n),
                         key=lambda mode: core_price(mode, fee)) for n in (8, 16))
        for modes in (CONTROL, CHEAP, best):
            show((fee, modes), square(modes, fee)+centered_charge)
    assert best == ("lambda", "scaled")
    for fee in (.5, 1.):
        lower = old+placement_floor(blocks, fee, False)+centered_charge
        show(("Disjoint cuts", fee), lower)
        assert compare(lower-halo)[1] > 0
        shared = old+placement_floor(blocks, fee, True)+centered_charge
        show(("Common placement", fee), shared)
        assert shared >= lower and compare(shared-halo, True)[1] > 0
    for dots in (False, True):
        lo, hi = amount, 3_000_000_000
        for _ in range(45):
            mid = (lo+hi)/2
            if compare(mid, dots)[1] < 0:
                lo = mid
            else:
                hi = mid
        available = (lo-amount)/(.5*WORDS)
        excess = (lo-amount-centered_charge)/copies
        print("Dots, tie, sums room from gross, folds/direction at unit fee", dots, lo, available, excess)
        for modes in (CHEAP, best):
            cost = square(modes, 0)+centered_charge
            folds = square(modes, 1)-square(modes, 0)
            crossing = (lo-cost)/folds
            assert 0 < crossing < .5
            print("Modes, folds, crossing, required reduction %", modes, folds, crossing, 100*(1-crossing))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    with ctx.workprec(128):
        report()
