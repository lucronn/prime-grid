"""Regression checks for complete-level corrections in Gaussian row sums."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd

from prime_norm_slope_order import pivot
from prime_norm_window_turns import (
    ANCHOR_BITS, H, SLOPE_BITS, WIDTHS, axis, binary_rank, log_interval, physical,
)


def crossing_test():
    """Arbitrary supports may touch non-isolated columns at only a few slopes."""
    distribution = Counter()
    columns = (0, 1, 2)
    for masks in product(range(8), repeat=4):
        rows = tuple(tuple((mask >> j & 1) << (j*h) for j in columns)
                     for h, mask in zip((0, 2, 4, 9), masks))
        rank = len(pivot(rows, columns)[0])
        outside = 0
        for j in columns:
            others = tuple(k for k in columns if k != j)
            if len(pivot(rows, others)[0]) == rank:
                outside |= 1 << j
        touched = sum(bool(mask & outside) for mask in masks)
        assert touched <= 3
        distribution[touched] += 1
    assert distribution[3] > 0
    print("adaptive masks", dict(distribution))


def level_test():
    stats = Counter()
    for n in (3, 7, 15, 31):
        m = 24
        low = n*m*2048
        origin = low+128*m+13
        # Reconstruct clipped levels on the entire allowed square box.
        parity = set()
        second = list(axis(4*low, 9))
        for x in axis(4*low, 1):
            for y in second:
                norm = (x+y)//2
                if norm % m == 13:
                    parity.symmetric_difference_update((norm,))
        for b in range(5):
            delta = 2048+b
            step = m*delta
            rows = []
            for a in range(512):
                start = origin+m*a
                if gcd(start, delta) != 1:
                    continue
                assert start-n*step > 0 and start+(3*n-1)*step < 4*low
                mask = sum(1 << (j+n) for j in range(-n, 3*n)
                           if start+j*step in parity)
                rows.append(mask)
                lower = mask & (2**n-1)
                upper = mask >> (2*n)
                stats["flag errors"] += (lower ^ upper).bit_count() % 2
                stats["fold errors"] += bool(lower ^ (upper & (2**n-1)) ^ (upper >> n))
            upper_rank = binary_rank([mask >> (2*n) for mask in rows])
            assert binary_rank(rows) == 2*n+upper_rank
            assert binary_rank(rows[:n]) < 2*n
            stats["short failures"] += 1
            stats["complete rank"] += 2*n
            stats["partial rank"] += upper_rank
            stats["anchors"] += len(rows)
    print("level ranks", dict(stats))


def bounds():
    assert 500 + 2*24 == 548 and 43+2001+1_000_000+549 < ANCHOR_BITS-2
    assert 24+549+29-999 == -397
    assert 47+20-500 == -433
    assert 48+2001+1_000_000-SLOPE_BITS < -1000
    assert (H//2+31)+1_000_000+2*2001-ANCHOR_BITS < -4_899_000
    log_low, log_high = log_interval(3)
    minimum_bits = 330_730_938
    eps = F(1, 2**180)
    lower = 1/(F(".03247138845")*H*log_high)-eps
    upper = 1/(F(".03225094861")*minimum_bits*log_low)+eps
    false = 1/(F(".03225094861")*(minimum_bits-256)*log_low*2**25)+F(1, 2**126)
    # The Gaussian inert-prime majorant uses m/phi(m)<32.
    log_d = 85_000_000*log_low
    occupancy = F(".006")
    assert (occupancy-F(1,2**25))**2*log_d**2 > 1024*(2*log_d+5)
    assert 2*85_000_000+3-SLOPE_BITS < -1_000_000
    for n in WIDTHS[:2]:
        pair = n*(n-1)*(upper**2+eps)
        one = n*(lower-false)-pair
        folded = n*lower-pair/2-2*n*(upper*occupancy+eps)
        print("alias error floors", n, float(one), float(folded))
    # An elementary divisor bound for all cyclic shifts, even adversarial ones.
    small = 29*2**16
    large = (H+15)//16
    assert small+large+46+24 < 23_000_000
    assert 8*320*10**9*365*86400 < 2**67
    print("collision exponent bound", small+large+46+24)


if __name__ == "__main__":
    crossing_test()
    level_test()
    bounds()
    physical()
