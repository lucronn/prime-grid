"""Certify row and column requirements of price-ordered prime search prefixes."""

from argparse import ArgumentParser
from decimal import localcontext
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from flint import arb, ctx
import numpy as np

import gfn_family_four_even_margin as primary
import gfn_family_four_prune as prune
from gfn_family_four_prune_price import labels_for


JOBS = 1_548_532


def price_order(live):
    classes, *_ = prune.even.census(live, depth=40)
    rows = primary.full_prices(classes, primary.reductions())
    assert len(rows) == 337 and all(a[0] < b[0] for a, b in zip(rows, rows[1:]))
    label = labels_for(live, rows)

    # Independently locate every 4096-entry block by its physical endpoints.
    def height(z):
        bits = (2 + 4*arb(int(z)).log()/arb(2).log())*(1 << 21)
        return int(bits.floor().unique_fmpz())

    index = {key: i for i, (_, key, _) in enumerate(rows)}
    cap = height(live[-1])-38
    bucket = prune.even.BUCKET
    for a in range(7):
        indices = np.flatnonzero(live % (2 << a) == (1 << a))
        for start in range(0, len(indices), 4096):
            block = indices[start:start+4096]
            lower = (height(live[block[0]])-374)//prune.even.SPAN
            upper = height(live[block[-1]])-38
            top = min(cap, -(-upper//bucket)*bucket)
            assert np.all(label[block] == index[lower, top, 2+4*a])
    order = np.argsort(label, kind="stable").astype("<i4")
    print("Price order SHA-256", sha256(order).hexdigest())
    return order


def verify_multiplicities(x, y, live, table):
    counts = np.bincount(table.ravel(), minlength=len(live)+1)
    counts[-1] = 0
    products = np.multiply.outer(x, y).ravel()
    products.sort()
    actual = products.searchsorted(live, side="right") - products.searchsorted(live)
    assert actual.min() > 0 and np.array_equal(actual, counts[:-1])
    print("Distinct live products, unique addresses, max copies",
          len(actual), np.count_nonzero(actual == 1), actual.max())
    return counts[table] == 1


def aligned(x, y, live, table, left, right, rank, quota, remove):
    # Singletons on one side are disjoint. Across sides take the larger bound.
    lowest = [np.argsort(cost, kind="stable")[:remove] for cost in (left, right)]
    floor = max(cost[group].sum() for cost, group in zip((left, right), lowest, strict=True))
    a, b = lowest
    kept = np.delete(np.delete(table, a, axis=0), b, axis=1)
    covered = np.bincount(kept.ravel(), minlength=len(live)+1)[:-1] > 0
    assert np.array_equal(covered, prune.enumerate_mask(np.delete(x, a), np.delete(y, b), live))
    lost = np.count_nonzero((rank[:-1] <= quota) & ~covered)
    assert floor <= lost
    print("Side, unavoidable losses at least, construction losses", len(x)-remove, floor, lost)


def prefix_limit(x, y, live, rank, positions, single):
    assert len(x) == len(y) and len(x) % prune.ALIGN
    side = len(x)//prune.ALIGN*prune.ALIGN
    # Rank at which the (side+1)-st key is forced, minus one.
    bound = min(int(np.sort(single.min(axis=a))[side]) for a in (0, 1))-1
    keep = []
    for axis in (1, 0):
        forced = np.any(single <= bound, axis=axis)
        load = np.count_nonzero(positions <= bound, axis=axis)
        optional = np.flatnonzero(~forced)
        discard = optional[np.argsort(load[optional], kind="stable")[:len(x)-side]]
        assert len(discard) == len(x)-side
        keep.append(discard)
    a, b = keep
    retained = prune.enumerate_mask(np.delete(x, a), np.delete(y, b), live)
    lost = rank[:-1][~retained]
    assert lost.min() == bound+1
    print("Largest prefix", side, bound, "dropped row and column indices", a, b)
    variance = Fraction("0.874092629")*bound
    gap = JOBS-Fraction(bound, 2)
    assert gap > 0
    print("Required retention, conditional upper chance at half",
          JOBS/bound, float(variance/(variance+gap**2)))


def analyze(name, order, x, y, live, table, unique):
    # One-based priority. Table index len(live) is an address outside the census.
    rank = np.empty(len(live)+1, dtype=np.int32)
    rank[order] = np.arange(1, len(live)+1, dtype=np.int32)
    rank[-1] = len(live)+1
    positions = rank[table]
    single = np.where(unique, positions, rank[-1])
    for label, axis in (("row", 1), ("column", 0)):
        first = positions.min(axis=axis)
        forced = single.min(axis=axis)
        assert np.all(first <= forced)
        print(name, label, "last first appearance, last required rank, never forced",
              first.max(), forced.max(), np.count_nonzero(forced == rank[-1]))
    prefix_limit(x, y, live, rank, positions, single)
    for quota in (JOBS, prune.FLOOR, len(live)):
        fixed = single <= quota
        left, right = fixed.sum(axis=1), fixed.sum(axis=0)
        active = [np.any(positions <= quota, axis=axis) for axis in (1, 0)]
        forced = [int(np.count_nonzero(cost)) for cost in (left, right)]
        sizes = [int(np.count_nonzero(mask)) for mask in active]
        print(name, quota, "active, forced, min lost per key", sizes, forced,
              [int(left.min()), int(right.min())])
        side = -(-max(forced)//prune.ALIGN)*prune.ALIGN
        if side <= len(x):
            assert max(sizes) <= side
            retained = prune.enumerate_mask(x[active[0]], y[active[1]], live)
            assert retained[order[:quota]].all()
            print("Smallest aligned side, fraction of raw cells omitted", side, 1-(side/len(x))**2)
        for remove in (3, 19):
            aligned(x, y, live, table, left, right, rank, quota, remove)


def main(path):
    live = prune.load(path, "<u8", prune.REFERENCE[40][2])
    assert len(live) == 4_093_353 and np.all(live[1:] > live[:-1])
    x, y = (np.asarray(sorted(axis), dtype="<u8") for axis in prune.even.axes())
    table = prune.addresses(x, y, live)
    unique = verify_multiplicities(x, y, live, table)
    analyze("height", np.arange(len(live)), x, y, live, table, unique)
    analyze("price", price_order(live), x, y, live, table, unique)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable inventory checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    with ctx.workprec(224), localcontext() as context:
        context.prec = 80
        main(parser.parse_args().live)
