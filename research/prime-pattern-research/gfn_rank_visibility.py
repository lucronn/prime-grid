"""Sharp all-row visibility under an iid finite inventory, with small exact controls."""

from fractions import Fraction
from itertools import combinations, product
from math import comb

from flint import arb, ctx

from gfn_late_tag import TARGET
from gfn_size_conditioning import HEIGHTS, INVENTORY, nominal


def exact_controls():
    """Enumerate conditional worlds and every unordered selection at three TV budgets."""
    trials = 0
    for n, k in ((4, 1), (5, 2), (5, 3)):
        lists = list(combinations(range(n), k))
        for m in range(n+1):
            for u in (Fraction(1, 9), Fraction(2, 3)):
                occupied = 1-(1-u)**m
                intersects = 1-Fraction(comb(n-m, k), comb(n, k))
                for share in (0, Fraction(2, 5), 1):
                    pick = intersects+share*max(0, occupied-intersects)
                    win = min(pick, occupied)
                    law = dict.fromkeys(lists, 0)
                    score = 0
                    for flags in product((0, 1), repeat=m):
                        count = sum(flags)
                        world = u**count*(1-u)**(m-count)
                        conditional = win/occupied if count else (pick-win)/(1-occupied)
                        for selected in lists:
                            clean = [i for i in selected if i < m]
                            marked = sum(flags[i] for i in clean)
                            if clean:
                                weight = conditional/intersects
                                if count:
                                    # Choose one marked row, then the remaining clean slots.
                                    weight *= Fraction(m*marked, count*len(clean))
                            else:
                                weight = (1-conditional)/(1-intersects)
                            mass = world*weight/len(lists)
                            law[selected] += mass
                            if marked:
                                score += mass
                    assert sum(law.values()) == 1 and score == win
                    tv = sum(abs(v-Fraction(1, len(lists))) for v in law.values())/2
                    assert tv == pick-intersects == score-min(occupied, intersects)
                    trials += 1
    print("Exact laws", trials)


def visible_cap(height, density, k, b):
    """Use a uniform lower bound on intersection probability through mean + .01."""
    n = INVENTORY
    s = nominal(height, 44)/nominal(height, b)
    u = density*nominal(height, b)
    upper = 1-(1-s)**k
    m0 = int(float(n*(s+arb(".01"))))+1
    assert m0 >= n*(s+arb(".01")) and m0 <= n-k
    assert m0*(1-u).log() < k*(1-arb(m0)/(n-k+1)).log()
    tail = (-arb(2)*n/10000).exp()
    assert tail < arb("1e-284")
    return upper+arb(0, tail)


def study():
    target = arb(str(TARGET))
    quarter = 83+(arb(5)/4).log()/arb(2).log()
    for height, density in product(HEIGHTS, (arb(1), arb(".99"))):
        occupied = 1-(1-density*nominal(height, 44))**INVENTORY
        assert occupied > target
        print("Height, density, occupation", height, float(density), float(occupied))
        for k in (11, 12, 13):
            for b in (48, 64, 79, quarter, 128, 256, 512):
                assert density*nominal(height, b) < 1-(1-arb(1)/INVENTORY)**k
            crossing = 44/(1-(1-target)**(arb(1)/k))
            b = int(float(crossing))
            assert b < crossing < b+1
            left, right, deep, full = (
                visible_cap(height, density, k, depth)
                for depth in (b, b+1, 4096, 65536)
            )
            assert left > target > right > deep > full
            if height == HEIGHTS[0] and density > arb(".995"):
                print("k, crossing, adjacent caps, TV at 4096 and 65536",
                      k, *map(float, (crossing, left, right, target-deep, target-full)))
        # Positive control selects eleven rows clean through 65536 when possible.
        mean = INVENTORY*nominal(height, 44)/nominal(height, 65536)
        risk = (40-mean*(1-(-arb(4)).exp())).exp()
        assert risk < arb("1e-900")
        if height == HEIGHTS[0] and density > arb(".995"):
            print("Deep clean expected, scarcity bound", float(mean), risk.str(6))
            for b in (48, 64, 79, quarter, 128, 256):
                print("All-clean null", float(b), float((nominal(height, 44)/nominal(height, b))**11))


if __name__ == "__main__":
    ctx.prec = 300
    exact_controls()
    study()
