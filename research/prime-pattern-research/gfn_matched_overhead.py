"""Apply a common per-key overhead assumption to both sides of the GFN cost comparison."""

from decimal import Decimal as D, localcontext

from gfn_disjoint_grid import SIZE as ONE
from gfn_shift_four import ADVERSE, SIZE as FOUR
from gfn_symmetric_budget import YEAR, screen, screen_price


# T4-years before any key-dependent overhead credit, nominal then 99% density.
# Reproduce with gfn_disjoint_grid.py (uncached) and gfn_shift_four.py (both caches).
UNCACHED = D("116248.84923197"), D("117403.02471350")
CACHED = D("116201.54927838"), D("117355.72475991")
SHIFTED = D("115969.203753843"), D("117124.162784565")
ORIGINAL = len(screen.LEFT), len(screen.RIGHT)
JOINT = ORIGINAL[0]-714, ORIGINAL[1]-424


def costs():
    unit = 4*D(str(screen.BAND))*screen.AXES/((1 << 38)*YEAR)
    early = unit*D("1.05")*(screen.FIRST-256)
    high = unit*D(".25")*(screen.STOP-screen.FIRST)
    for base, batches, size in ((16857, 2, ONE), (12705, 2, ONE), (14539, 3, FOUR)):
        def price(ratio):
            return screen_price(base, ratio, batches=batches, axes=size)

        ratio = D(2*size)/screen.AXES
        assert abs(price(D(1))-price(ratio)-(early+high)*(1-ratio)) < D("1e-45")
    return early, high


def compare(label, size, totals, early, high):
    deficits = [new-old for new, old in zip(totals, ADVERSE, strict=True)]
    deficit = max(deficits)
    overhead = early+high
    print(label, "adverse deficits", *deficits)
    # Keep early bands and the five-point allowance for new costs fixed.
    residual = high*D(".20")/D(".25")*(sum(JOINT)-2*size)/sum(ORIGINAL)
    print("Scaling the original residual only, gain and margin",
          round(residual, 8), round(residual-deficit, 8))
    print("Unilateral, matched, high-only fractions",
          *(round(max(D(0), deficit/amount), 8) for amount in (
              overhead*(sum(ORIGINAL)-2*size)/sum(ORIGINAL),
              overhead*(sum(JOINT)-2*size)/sum(ORIGINAL),
              high*(sum(JOINT)-2*size)/sum(ORIGINAL))))
    for tile in (1, 32, 128, 256):
        def blocks(keys):
            return (keys+tile-1)//tile

        raw = tuple(map(blocks, ORIGINAL))
        old = tuple(map(blocks, JOINT))
        new = (blocks(size),)*2
        side_gains = [overhead*(j-r)/k for k, j, r in zip(raw, old, new, strict=True)]
        gain = overhead*(sum(old)-sum(new))/sum(raw)
        assert min(side_gains) <= gain <= max(side_gains)
        # Fully linear charge. A different implementation can cost more per new key.
        markup = (gain-deficit)*sum(raw)/(overhead*sum(new))
        left = max(D(0), (deficit-side_gains[1])/(side_gains[0]-side_gains[1]))
        print("Tile, gain, minimum margin, markup, left threshold, left and right gains",
              tile, *(round(x, 8) for x in (gain, gain-deficit, markup, left, *side_gains)))
        for fraction in (D(0), D(".5"), D(1)):
            for extra in (D(0), markup):
                control = overhead*((1-fraction)+fraction*sum(old)/sum(raw))
                revised = overhead*((1-fraction)+fraction*(1+extra)*sum(new)/sum(raw))
                margin = control-revised-deficit
                expected = fraction*(gain-extra*overhead*sum(new)/sum(raw))-deficit
                assert abs(margin-expected) < D("1e-45")
                if fraction == 1 and extra == markup:
                    assert abs(margin) < D("1e-45")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable price and inventory checks")
    with localcontext() as context:
        context.prec = 60
        assert ORIGINAL == (3700, 2926) and JOINT == (2986, 2502)
        assert (ONE, FOUR) == (2399, 2400)
        early, high = costs()
        print("Early and high overhead", round(early, 10), round(high, 10))
        compare("Shift one", ONE, UNCACHED, early, high)
        compare("Shift one cached", ONE, CACHED, early, high)
        compare("Shift four cached", FOUR, SHIFTED, early, high)
