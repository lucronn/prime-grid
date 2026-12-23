"""Bound same-product groups for any list admitted by the 42-bit price prefixes."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D
from math import comb, lcm, prod

import numpy as np
from flint import arb, ctx

from gfn_discovery_parity_grid import LOW, N, SIZE, VARIABLE, family_ranks
from gfn_discovery_parity_price import small_powers
from gfn_discovery_prefix42 import CASES, SIZE42, blocks, inventory, limits


def needed(histogram, target, free):
    """Take the most capacious products first, with 'free' jobs used already."""
    taken = 0
    for size in range(len(histogram)-1, free, -1):
        cap = size-free
        count = min(int(histogram[size]), (target+cap-1)//cap)
        target -= count*cap
        taken += count
        if target <= 0:
            return taken
    raise ValueError("insufficient capacity")


def bounds(histogram, jobs):
    groups = int(sum(histogram[1:]))
    additional = jobs-groups
    assert additional > 0
    total = sum(k*int(n) for k,n in enumerate(histogram))
    assert total-sum(histogram[2::2]) >= jobs  # odd occupancies possible
    assert total-sum(histogram[1::2]) >= jobs  # enough disjoint pairs
    fewest = needed(histogram,jobs,0)
    repeats = needed(histogram,additional,1)
    print("Jobs, groups min/max, minimum grouped jobs, disjoint pairs min/max",
          jobs, fewest, groups, additional+repeats, (additional+1)//2, jobs//2)
    return groups


def marked(columns, rows, cells, prefix):
    active = np.zeros((SIZE,SIZE), dtype=np.bool_)
    active.flat[cells[:prefix]] = True
    bits = np.zeros(comb(len(VARIABLE),5), dtype=np.uint64)
    ds = sorted({row.d for row in rows})
    assert len(ds) == 61 and all(x+6 == y for x,y in zip(ds,ds[2:]))
    for i, _, ranks in family_ranks(columns,rows,active):
        mark = np.uint64(1 << ds.index(rows[i].d))
        assert not (bits[ranks] & mark).any()
        bits[ranks] |= mark
    counts = np.bincount(np.bitwise_count(bits))
    assert sum(k*int(n) for k,n in enumerate(counts)) == prefix
    return counts, bits, ds, active


def by_product(columns, rows, active):
    history = {}
    for i,row in enumerate(rows):
        pair, remainder = divmod(row.key,row.d)
        assert not remainder
        for index in np.flatnonzero(active[i]):
            product = pair*columns[index][0]
            history[product] = history.get(product,0) | (1 << ((row.d-458)//2))
    # Test arithmetic progressions directly in the even multipliers.
    for mask in history.values():
        if mask.bit_count() < 13:
            continue
        starts = mask
        for offset in range(3,37,3):
            starts &= mask >> offset
        assert starts == 0
    return Counter(mask.bit_count() for mask in history.values())


def multiplier_bound(bits, ds):
    # Factor out duplicated multiplier lists, with their actual weights.
    masks, weights = np.unique(bits[bits != 0], return_counts=True)
    largest = 0
    exceptions = Counter()
    for raw, count in zip(masks,weights,strict=True):
        word = int(raw)
        multiple = 1
        while word:
            index = (word & -word).bit_length()-1
            multiple = lcm(multiple,ds[index])
            word &= word-1
        largest = max(largest,multiple)
        if multiple >= (1 << 147):
            exceptions[int(raw).bit_count()] += int(count)
    print("Unique multiplier masks, maximum lcm, bits, exceptions",
          len(masks), largest, largest.bit_length(), dict(exceptions))


def line(bits, ds, columns, rows, active, full=False):
    starts = bits.copy()
    for j in range(1,13):
        starts &= bits >> (2*j)
    number = int(np.bitwise_count(starts).sum())
    ranks = np.flatnonzero(starts)
    print("13-term windows, products", number, len(ranks))
    if full:
        assert (number,len(ranks)) == (112,87)
    if not len(ranks):
        return
    rank = ranks[0]
    word = int(starts[rank])
    offset = (word & -word).bit_length()-1
    required = ds[offset:offset+25:2]
    assert len(required) == 13
    products = []
    for i,mask,values in family_ranks(columns,rows,active):
        if rows[i].d in required and (values == rank).any():
            j, = np.flatnonzero(mask)[values == rank]
            products.append((rows[i].d, rows[i].key*columns[j][0]//rows[i].d))
    assert [x for x,_ in products] == required and len(set(x for _,x in products)) == 1
    print("First rank and 13 multipliers, S", int(rank), required, products[0][1])


def end_bound(prices):
    # Any complete line has a last job with S >= LOW/d for its starting d.
    lower = []
    mixed, plain = blocks.RATES
    for d in range(458,509,2):
        if d % 3 == 0:
            continue
        s = (LOW+d-1)//d
        last = d+72
        w = s*s*prod(small_powers(last))
        exact = (N*arb(last*s).log()-arb(2*w).log())/arb(2).log()
        length = int(exact.floor().unique_fmpz())
        suffix = N*((last & -last).bit_length()-1)-1
        cost = mixed*(length-blocks.ORIGIN-suffix)+plain*suffix
        lower.append((int(cost*blocks.KEY_SCALE),d,length))
    key,d,length = min(lower)
    print("Cheapest possible last key, start, length, strictly lower count",
          key,d,length,int(np.searchsorted(prices,key)))
    for value,(jobs,*_) in CASES.items():
        rank = limits(jobs)[-1][-1]
        print("Density, last key and gap in seconds",value, prices[rank-1],
              float((key-int(prices[rank-1]))/blocks.KEY_SCALE/1000))


def main():
    with redirect_stdout(None), ctx.workprec(224):
        columns, rows, cells, prices = inventory()
    with ctx.workprec(224):
        end_bound(prices)
    del prices
    for density,(jobs,*_) in CASES.items():
        prefix = limits(jobs)[-1][-1]
        print("Density and last eligible prefix", density,prefix)
        counts, bits, ds, active = marked(columns,rows,cells,prefix)
        print("Histogram 1 to max", counts[1:].tolist())
        groups = bounds(counts,jobs)
        line(bits,ds,columns,rows,active)
        multiplier_bound(bits,ds)
        if density == D(1):
            distribution = by_product(columns,rows,active)
            assert distribution == {i:int(n) for i,n in enumerate(counts) if i and n}
            assert sum(distribution.values()) == groups
        del active, bits
    counts, bits, ds, active = marked(columns,rows,cells,SIZE42)
    moments = tuple(sum(i**j*int(n) for i,n in enumerate(counts) if i) for j in (0,1,2,4))
    assert moments == (815023, SIZE42, 25642389, 3330926325)
    print("Full moments", moments)
    line(bits,ds,columns,rows,active,full=True)
    multiplier_bound(bits,ds)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    main()
