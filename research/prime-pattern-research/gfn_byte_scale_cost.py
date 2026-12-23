"""Sensitivity to per-warp constant loads, with no time assigned to unmeasured code."""

from decimal import Decimal as D, localcontext

from gfn_pair_envelope import N
from gfn_ring_interval_cost import EXPECTED, REFERENCE, prices

OLD = 310+11*4
CORE = 144+12+48+48+12+10+16
TILES = 128
START = 32*32
ORDINARY = 8257*256
EXIT = 8323*256
STEP = 8_033_501_696
BASE_RING = STEP-(ORDINARY-N)*770


def charge(pinned, mode, folded=False):
    # Pinned words have one load for all 128 tiles of the ring.
    panel = 2*(18-pinned)+D(2*pinned)/TILES
    bias_words = 3 if folded else 12
    field_words = 9
    if mode == "distinct":
        # Four distinct values per word per warp. Ignore instruction boundaries.
        constants = D(bias_words+field_words)/4
    elif mode == "vector":
        # Optimistic one shared wave per four-register load, including broadcasts.
        constants = 2*((bias_words+3)//4+(field_words+3)//4)
    elif mode == "scalar":
        constants = 2*(bias_words+field_words)
    else:
        raise ValueError(mode)
    return CORE+panel+12+constants+(12 if folded else 0)


def savings(cost, mode, folded=False):
    # Charge one extra full warp per 16 rows for the initial pair of slopes
    # and quotient, without deducting the previous bootstrap. No hoist at exit.
    local = 1-(N+START)*cost/(N*OLD)
    ring = OLD*N-cost*(N+START)-START*(770-OLD)
    last = 770*ORDINARY-(770-OLD+charge(0, mode, folded))*EXIT
    def relative(count):
        return ((count-1)*ring+last)/((count-1)*BASE_RING+STEP)
    return local, relative(1584), relative(1537)


def sensitivity():
    assert CORE == 290 and (1039+2382+1022)*11*2**17+770*ORDINARY == STEP
    mixed, plain, draw, export = REFERENCE
    baseline = prices(*REFERENCE)
    assert tuple(round(x, 6) for x in baseline) == EXPECTED
    print("Loading, folded offsets, first passing pinned count")
    for mode in ("distinct", "vector", "scalar"):
        for folded in (False, True):
            good = [k for k in range(19)
                    if savings(charge(k, mode, folded), mode, folded)[0] >= D(".10")]
            print(mode, folded, min(good, default="none"))
    print("Loading, pinned words, cost, affected %, mixed %, plain %, conditional T4-years saved")
    for mode, k in (("distinct", 13), ("vector", 0), ("vector", 15), ("vector", 16),
                    ("vector", 18), ("scalar", 18)):
        cost = charge(k, mode)
        local, gain_m, gain_p = savings(cost, mode)
        alternative = prices(mixed*(1-gain_m), plain*(1-gain_p), draw, export)
        delta = [x-y for x, y in zip(baseline, alternative, strict=True)]
        print(mode, k, cost, *(round(100*ratio, 6) for ratio in (local, gain_m, gain_p)),
              *(round(years, 6) for years in delta))
    for percent in (D(".5"), D(1)):
        factor = 1-percent/100
        bill = prices(mixed*factor, plain*factor, draw, export)
        print("If both timings improve by", percent, "%, T4-years saved",
              *(round(x-y, 6) for x, y in zip(baseline, bill, strict=True)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks on schedule and price")
    with localcontext() as context:
        context.prec = 60
        sensitivity()
