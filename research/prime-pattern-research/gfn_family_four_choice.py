"""Bound savings from choosing the cheapest shallow rows at the 85-bit quotas."""
from argparse import ArgumentParser
from collections import Counter
from decimal import localcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import accumulate
from math import ceil, floor
from pathlib import Path
from struct import pack

import numpy as np
from flint import ctx

from gfn_family_four_joint import CAP, MIXED_TRIAL, depth, independent, order, primary, square
from gfn_family_four_twist_cost import height


SPAN = primary.SPAN
MIXED = square.RATE * MIXED_TRIAL[0]
PLAIN = square.menu.PLAIN_K * MIXED_TRIAL[1]
RAW_MIXED = square.menu.MIXED * MIXED_TRIAL[2]
RAW_PLAIN = square.menu.PLAIN * MIXED_TRIAL[3]
SCALE = 10**9


def charge(b, top, shift, credits, *, all_eligible=False):
    """Primary arithmetic in ms, including the original checkpoint adjustment."""
    suffix = shift*square.N - 1
    mixed = (b - 2*shift)*square.M
    plain = (2*shift - 1)*square.P
    credit = min(credits[beta, shift] for beta in range(b, top//SPAN + 1))
    if all_eligible:
        return (top-suffix)*MIXED + suffix*PLAIN - credit
    assert top >= suffix + mixed and suffix >= plain
    return (mixed*MIXED + plain*PLAIN + (top-suffix-mixed)*RAW_MIXED
            + (suffix-plain)*RAW_PLAIN - credit)


def lengths(group):
    """Enclose each length using the same W range as the original class pricing."""
    first, last = int(group[0]), int(group[-1])
    width = last-first
    left, right = height(first), height(last)
    assert width > 0 and 0 <= (right-left)*width < 1 << 63
    # f(z) = N log2(4 z^4) is concave. Above its chord the error is at most
    # sup |f''| width²/8 <= N (width/first)². Allow one for flooring endpoints.
    chord = left + (group-first)*(right-left)//width
    pad = 1 + ceil(F(square.N*width**2, first**2))
    return chord-374, chord+pad-38, right-38


def bounds(live, credits):
    """Return the old histogram and three integer-ms prices per shallow row."""
    rows = np.empty((3, len(live)), dtype=np.int32)
    limit = np.iinfo(np.int32).max
    counts = Counter()
    low_byte = live.view(np.uint8)[::8]
    highest = height(live[-1])-38
    done = ambiguous = 0
    for valuation in range(7):
        shift = 2 + 4*valuation
        values = live[low_byte % (2 << valuation) == 1 << valuation].astype(np.int64)
        origins = {}
        for beta in (316, 317):
            base = charge(beta, beta*SPAN, shift, credits)
            fast = charge(beta, beta*SPAN, shift, credits, all_eligible=True)
            # The largest scaled price fits int64, and its ms ceiling fits int32.
            assert 0 < fast <= base
            assert ceil(base*SCALE) + SPAN*ceil(RAW_MIXED*SCALE) < limit*SCALE < 1 << 63
            origins[beta] = floor(base*SCALE), ceil(base*SCALE), floor(fast*SCALE)

        for start in range(0, len(values), 4096):
            group = values[start:start+4096]
            low, high, top = lengths(group)
            bucket = (top+square.BUCKET-1)//square.BUCKET * square.BUCKET
            counts[int(low[0])//SPAN, min(highest, bucket), shift] += len(group)
            assert 316*SPAN <= low[0] and high[-1] < 318*SPAN
            ambiguous += int(np.count_nonzero((low < 317*SPAN) & (high >= 317*SPAN)))
            lower, upper, eligible = rows[:, done:done+len(group)]
            lower.fill(limit)
            upper.fill(0)
            eligible.fill(limit)
            # At fixed beta the price increases with length. Check both sides
            # of a span transition, since the new mixed credit can lower it.
            for beta, (base_lo, base_hi, fast_lo) in origins.items():
                first = np.maximum(0, low - beta*SPAN)
                last = np.minimum(SPAN-1, high - beta*SPAN)
                valid = first <= last
                x, y = first[valid], last[valid]
                down = (base_lo + x*floor(RAW_MIXED*SCALE)) // SCALE
                up = (base_hi + y*ceil(RAW_MIXED*SCALE) + SCALE-1) // SCALE
                fast = (fast_lo + x*floor(MIXED*SCALE)) // SCALE
                lower[valid] = np.minimum(lower[valid], down)
                upper[valid] = np.maximum(upper[valid], up)
                eligible[valid] = np.minimum(eligible[valid], fast)
            done += len(group)
    assert done == counts.total() == len(live)
    assert np.all(rows[2] > 0) and np.all(rows[2] <= rows[0]) and np.all(rows[0] <= rows[1])
    digest = sha256(b"".join(pack("<4I", *key, size) for key, size in sorted(counts.items())))
    assert digest.hexdigest() == order.even.CLASS_DIGEST[40]
    print("Rows with ambiguous span count", ambiguous)
    return counts, rows


def run(paths):
    assert RAW_MIXED >= MIXED and RAW_PLAIN >= PLAIN
    for path, digest in zip(paths[1:], order.RANKS, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    keys, floors, funded = independent.verify_order(paths)
    credits = primary.reductions()
    live = np.memmap(paths[0], dtype="<u8", mode="r")
    counts, rows = bounds(live, credits)
    assert set(keys) == set(counts)
    prices = [charge(*key, credits) for key in keys]
    assert prices == sorted(prices)
    transferred = primary.charged(order.Budget(prices, floors, depth.LOSS))
    shallow = list(accumulate(counts[key] for key in keys))
    cheapest = primary.charged(order.Budget(prices, shallow, 0))
    quotas = [depth.quotas(depth.BASE_WINDOWS, CAP, density).jobs for density in depth.YIELDS]
    sizes = sorted(n-loss for n in quotas for loss in (0, depth.LOSS))
    rows.partition(sizes, axis=1)
    for quota in quotas:
        reference = transferred(quota)
        assert reference == funded(quota)
        print("85-bit quota and transferred primary seconds", quota, reference)
        # Only primary purchases vary. Hold incident, screening and proof reserves fixed.
        for jobs in (quota, quota-depth.LOSS):
            low, high, fast = map(int, rows[:, :jobs].sum(axis=1, dtype=np.int64))
            capped = 1000*cheapest(jobs)
            assert fast <= low <= capped <= 1000*reference
            print("Jobs, class seconds, length brackets ms, all eligible lower ms",
                  jobs, capped//1000, low, high, fast)
            # Apply the same final whole-second charge to all four budgets.
            savings = [F(1000*(reference-ceil(F(cost, 1000))), primary.YEAR)
                       for cost in (capped, high, low, fast)]
            print("Saving in T4-years, classes, length range, all eligible ceiling",
                  *(round(float(value), 9) for value in savings))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep inventory and rounding checks enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs=3, type=Path, help="live.bin ranks.bin check-ranks.bin")
    with ctx.workprec(224), localcontext() as context:
        context.prec = 70
        run(parser.parse_args().paths)
