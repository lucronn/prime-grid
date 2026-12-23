"""Envelope for generic rank-optimal rational blocks with independent rows."""

from functools import cache
from math import log2, prod
from random import Random

from flint import fmpz_mat, fmpz_poly

from gfn_discovery_odd_189_cost import B, EARLY_YEARS, optimum, reference
from gfn_discovery_odd_price import carry
from gfn_discovery_smooth_maps import AXES, CONTROL, orders_for, partitions, phi, return_costs
from gfn_discovery_smooth_square import bases, physical
from gfn_discovery_smooth_twist import (
    ADOPTED, FLOOR, HALF, K, ODD, arithmetic, late_bill, plans,
)


@cache
def block(group, method, fields):
    orders = orders_for(group)
    free = prod(3 if p == 3 else 2 for p in group)
    constants = 2*prod(group)-orders.total()-free
    additions = 0
    for order, count in orders.items():
        n = phi(order)
        if n == 1:
            continue
        inputs = (n-1)**2 if method == "independent" else n*(n-1)-1
        outputs = n*(n-1)
        if method in ("direct", "shared"):
            costs = return_costs(order, fields)
            outputs = costs[0] if method == "direct" else min(costs)
        additions += count*(inputs+outputs)
    return constants, additions


@cache
def cheapest(group, fee, method, fields):
    def charge(part):
        total = 0
        for sub in part:
            constants, additions = block(sub, method, fields)
            total += (3*constants+fee*additions)*(prod(group)//prod(sub))
        return total
    return min((charge(part), part) for part in partitions(group))


@cache
def axis_projection(p):
    """Count nontrivial rows on reaching and leaving the signed-axis blocks."""
    half = (p-1)//2
    count = 2
    backward = 0
    z = fmpz_poly([0, 1])
    for cosine in (True, False):
        orders = []
        rows = []
        for d in range(1, p):
            if (p-1) % d or (half % d == 0) != cosine:
                continue
            modulus = fmpz_poly.cyclotomic(d)
            columns = [z**i % modulus for i in range(half)]
            for j in range(phi(d)):
                row = [x[j] for x in columns]
                rows.append(row)
                orders.append(d)
                if d > 1 and sum(map(bool, row)) >= 2:
                    count += 1
        inverse = fmpz_mat(rows).inv()
        for i in range(half):
            support = {d for j, d in enumerate(orders) if inverse[i, j]}
            backward += len(support) > 1
    sine = 0 if half & (half-1) == 0 else half
    assert count == half+1+sine
    assert backward == (half if half > 1 else 0)+sine
    return count, backward


def square(group, s, fields, fee, wide, method):
    """Price both directions including one shifted exit for every layout."""
    r = prod(group)
    size = r << s
    f = len(fields)
    bank = tuple(fields) if method in ("direct", "shared") else ()
    maps, part = cheapest(group, fee, method, bank)
    pairs = sum(r-r//p for p in group)
    signs = pairs-r+1
    exceptions = 1 << len(group)
    sums = 2*(pairs+signs)+exceptions+5*((r-1)//2)
    # 7s/2 binary products, one half exit, two reductions, a square and twist.
    units = size*(carry(f, wide) + f*((7*s+1)/2+2+2*wide))
    operands = 2*(f//2)+2*(f+2)*((f+1)//2)
    units += fee*size*(operands+2*s*f)
    units += (2*maps+fee*sums)*f*(1 << s)
    return units, r, s, f, part


def report():
    layouts = list(plans())
    work = float(arithmetic())
    extra = float(late_bill(4*HALF)-late_bill(HALF))
    base = float(ADOPTED)-EARLY_YEARS-float(late_bill(HALF))
    scale = (44+log2(HALF))/B
    old, _ = optimum(base*scale, 1, 21)
    print("Layouts, above floor", len(layouts), sum(min(ps) >= FLOOR for _, _, ps, _, _ in layouts))
    print("Paid outputs per axis", [(p, axis_projection(p)) for p in ODD])
    short, = [item for item in layouts if prod(item[0]) == 465_465 and item[1] == 2]
    group, s, fields, slack, stock = short
    rng = Random(20261221984)
    probes = sum(physical(x, powers, rng, prod(group), s, fields) for x, powers in bases())
    print("Best length, margin, stock, minimum field, probes", prod(group), slack, stock,
          min(fields), probes)
    for fee in (.25, .5, 1):
        for wide in (1, 2):
            control = reference(wide)-11*CONTROL+fee*CONTROL*(88+36*11)
            dots = control+3.5*fee*11*CONTROL
            for method in ("independent", "paired", "direct", "shared"):
                results = []
                staged = []
                both = []
                panel = [short] if method in ("direct", "shared") else layouts
                for group, s, fields, _, _ in panel:
                    row = square(group, s, fields, fee, wide, method)
                    if group == AXES and s == 3 and method == "paired" and fee == .5:
                        gap = work*(row[0]/control-1)+extra
                        assert round(gap, 3) == {1: 5557.003, 2: 8921.533}[wide]
                    results.append((min(fields), row))
                    units, r, _, f, part = row
                    forward = sum(axis_projection(p)[0]*(r//p) for p in group)
                    backward = sum(axis_projection(p)[1]*(r//p) for p in group)
                    step = 2*fee*f*(1 << s)
                    staged.append((units+step*forward, r, s, f, part))
                    both.append((units+step*(forward+backward), r, s, f, part))
                for cutoff in ((0,) if len(panel) == 1 else (0, FLOOR)):
                    rows = [row for low, row in results if low >= cutoff]
                    winner = min(rows)
                    fixed = work*(winner[0]/control-1)+extra
                    target = control*(1-extra/work)
                    cheaper = sum(row[0] < target for row in rows)
                    best, bits = optimum((base+fixed-extra)*scale, 1, K)
                    unfused, _ = optimum((base+work*(winner[0]/dots-1))*scale, 1, K)
                    print(f"{fee} {wide} {method} "
                          f"{'native' if cutoff else 'all'} {cheaper}/{len(rows)} "
                          f"fixed {fixed:.3f} optimized {best-old:.3f} at {bits:.6f} "
                          f"unfused {unfused-old:.3f}", *winner[1:])
                for label, panel_rows in (("Staged", staged), ("Both", both)):
                    winner = min(panel_rows)
                    changes = [work*(winner[0]/cost-1) for cost in (control, dots)]
                    relaxed = [optimum((base+change)*scale, 1, K) for change in changes]
                    print(label, fee, wide, method, "fixed", round(changes[0]+extra, 3),
                          "optimized fused, unfused", [round(price-old, 3) for price, _ in relaxed],
                          "bits", round(relaxed[0][1], 6), *winner[1:])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable cross-checks")
    report()
