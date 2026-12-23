"""Peak-load sensitivity of the weighted carry on fixed and split ring placements."""

from collections import Counter
from fractions import Fraction
from functools import cache

from gfn_aligned_octet_placement import CARRY, FORWARD, INVERSE, LANES, MIDDLE, WORK


ORIGINAL = (INVERSE, FORWARD, CARRY)
COMPACT = (1015, FORWARD, 681)
COLS = 11*(1 << 17)
EXIT = 726
SM_LANES = 40*512
# The two paired column species and the carry occupy 76 of 80 half-blocks.
ROLES = ("II", "IF", "IC", "FF", "FC", "CC", "I", "F", "C", "")


def assignments():
    for empty in range(3):
        singles = 4-2*empty
        for i in range(singles+1):
            for f in range(singles-i+1):
                c = singles-i-f
                for ii in range((22-i)//2+1):
                    for ff in range((22-f)//2+1):
                        for both in range(min(22-i-2*ii, 22-f-2*ff)+1):
                            ic = 22-i-2*ii-both
                            fc = 22-f-2*ff-both
                            left = 32-c-ic-fc
                            if left<0:
                                continue
                            assert left%2==0
                            counts = (ii, both, ic, ff, fc, left//2, i, f, c, empty)
                            assert sum(counts)==40
                            yield counts


def epochs(cost):
    i, f, c = cost
    return ((1, i, i, 0), (1, i, 0, c), (125, i, f, c), (2, 0, f, c), (1, 0, f, 0))


@cache
def peaks(pairs, cost, bootstrap=False):
    values = []
    for index, (copies, i, f, c) in enumerate(epochs(cost)):
        if index==1 and bootstrap:
            c += Fraction(c, 16)
        weights = {"I":i, "F":f, "C":c}
        peak = max(sum(weights[key] for key in pair) for pair in pairs)
        values.append(copies*peak)
    return tuple(values)


def split(cost):
    # Twenty inverse and twenty forward halves. Upper halves carry on the
    # first 32 SMs, then handle the four extra inverse and four forward pieces.
    total = 0
    for copies, i, f, c in epochs(cost):
        total += copies*max(i+c, f+c, Fraction(2*f+i,2), Fraction(3*f,2))
    i, f, c = cost
    assert total == Fraction(3*(i+f),2)+i+c+127*(f+c)
    return total


def saving(n, delta, peak=None):
    exit_delta = COLS*(INVERSE-COMPACT[0])+LANES*(CARRY-EXIT)
    internal = WORK if peak is None else SM_LANES*peak+COLS*MIDDLE
    return Fraction((n-1)*SM_LANES*delta+exit_delta, WORK+(n-1)*internal)


def control_gain(n, original, revised):
    """The earlier split-only comparison has identical exit costs on both arms."""
    work = WORK+(n-1)*(SM_LANES*original+COLS*MIDDLE)
    return Fraction((n-1)*SM_LANES*(original-revised), work)


def compare():
    outcomes = Counter()
    shapes = {}
    supports = set()
    for counts in assignments():
        pairs = tuple(role for role, count in zip(ROLES, counts, strict=True) if count)
        supports.add(pairs)
        old, new = peaks(pairs, ORIGINAL), peaks(pairs, COMPACT)
        change = tuple(x-y for x,y in zip(old, new, strict=True))
        assert 0<=change[2]<=125*14 and change[-1]==0
        total = sum(change)
        assert (total==1956) == ("IF" not in pairs and "FF" not in pairs)
        outcomes[total] += 1
        shapes.setdefault(total, (counts, change))
    small, large = min(outcomes), max(outcomes)
    print("Role histograms, supports, distinct changes", sum(outcomes.values()), len(supports), len(outcomes))
    assert (sum(outcomes.values()), len(supports), len(outcomes)) == (20952,352,10)
    # Charge the old carry one whole extra warp in the startup epoch
    # and the new carry none, then reverse the two charges.
    loads = {(sum(peaks(p,ORIGINAL,x)),sum(peaks(p,COMPACT,y)))
             for p in supports for x in (False,True) for y in (False,True)}
    assert max(o-w for o,w in loads)==large==1956
    for key in (small,large):
        print("Total, count, assignment, changes", key, outcomes[key], *shapes[key])
    base = split(ORIGINAL)
    delta = base-split(COMPACT)
    print("Split loads, change", base, split(COMPACT), delta)
    for n in (1584,1537):
        bonus = Fraction(2*CARRY,16)
        ordinary = saving(n,large+bonus)
        loose = saving(n, 14*126+3*2*(CARRY-COMPACT[2])+bonus)
        low = saving(n,delta-Fraction(COMPACT[2],16))
        high = saving(n,delta+Fraction(CARRY,16))
        print("Length, %, ordinary maximum, loose bound, split bootstrap range",
              n, *(round(100*float(r),7) for r in (ordinary,loose,low,high)))
        assert ordinary<=loose<Fraction(1,100)<low<high
        fixed = max(saving(n,o-w,o) for o,w in loads)
        old_min = min(o for o, _ in loads)
        old_max = max(o for o, _ in loads)
        migrated = saving(n, old_max-min(w for _, w in loads), old_max)
        split_min = saving(n,delta-Fraction(COMPACT[2],16),base)
        split_max = saving(n,delta+Fraction(CARRY,16),base+Fraction(CARRY,16))
        print("Peak normalization %, fixed, changed placement, split lower and upper",
              *(round(100*float(r),7) for r in (fixed,migrated,split_min,split_max)))
        assert fixed < Fraction(1,100) < migrated < split_min < split_max
        pilot_min = control_gain(n, old_min, base+Fraction(CARRY,16))
        pilot_max = control_gain(n, old_max, base)
        print("Existing split-only control, min and max modeled %", n,
              *(round(100*float(r),7) for r in (pilot_min,pilot_max)))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable placement checks")
    compare()
