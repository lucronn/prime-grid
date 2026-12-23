"""Joint projection and evaluation bounds over the complete field inventory."""

from collections import Counter
from functools import cache
from math import comb, log2, prod

from flint import arb, ctx, fmpz

from gfn_discovery_odd_189_cost import B, EARLY_YEARS, optimum, reference
from gfn_discovery_smooth_bound import cheapest, square
from gfn_discovery_smooth_joint import GROUP, PARTS, primes
from gfn_discovery_smooth_maps import CONTROL, orders_for, partitions, phi
from gfn_discovery_smooth_twist import ADOPTED, HALF, K, arithmetic, late_bill, plans


SCALE = 1 << 48


@cache
def bits(d):
    """Round logs down. Exact powers of two need no interval."""
    if d & (d-1) == 0:
        return SCALE*(d.bit_length()-1)
    with ctx.workprec(128):
        return int((SCALE*arb(d).log()/arb(2).log()).floor().unique_fmpz())


def index(group):
    """Index of the integral signed monomial algebra in its cyclotomic product."""
    g = prod(group)
    exponents = Counter()
    for q in group:
        half = (q-1)//2
        for p in primes(half):
            n = half
            while n % p == 0:
                exponents[p] += 2*half*(g//q)
                n //= p
    for d, count in orders_for(group).items():
        for p in primes(d):
            n = d
            exponents[p] += count*(phi(d)//(p-1))
            while n % p == 0:
                exponents[p] -= count*phi(d)
                n //= p
    assert all(v >= 0 and v % 2 == 0 for v in exponents.values())
    return {p: v//2 for p, v in exponents.items() if v}


@cache
def minor(n, fixed_nodes):
    """Lower bound in scaled bits for a largest n-row evaluation determinant."""
    if n == 1:
        return 0
    count = 2*n-1
    total = 0
    for p in range(2, count):
        if not fmpz(p).is_prime():
            continue
        buckets = p+1
        while buckets < count:
            per, extra = divmod(count, buckets)
            total += bits(p)*(buckets*per*(per-1)//2+extra*per)
            buckets *= p
    average = total*n//(2*count)
    if not fixed_nodes:
        return average
    # Choose n finite nodes in two consecutive groups, leaving the central gap.
    half = n//2
    assert 2*half == n
    selected = sum(2*(half-d)*bits(d) for d in range(1, half))
    for gap in range(1-half, half):
        selected += (half-abs(gap))*bits(2*n-2-half+gap)
    return max(average, selected)


@cache
def gram_minor(n):
    """Twice the average log determinant plus the count of maximal minors."""
    return 2*minor(n, False)+bits(comb(2*n-1, n))


@cache
def possible_units(group):
    # A length-one sector has one choice, except for the three choices at 3.
    # A higher-degree simple sector can involve only one 2-power sine axis.
    lengths = [(p-1)//2 for p in group if p > 3]
    return (3 if 3 in group else 1)*(1+sum(a for a in lengths if a & (a-1) == 0))


@cache
def block(group, method):
    g = prod(group)
    factors = orders_for(group)
    length = 2*g-factors.total()
    constants = length-prod(3 if q == 3 else 2 for q in group)
    if method in ("unshared", "free"):
        total = prod(1+2*((p-1)//2)**2 for p in group)
        additions = 2*total-g-length
        if method == "free":
            additions = max(0, additions-2*g+3**len(group))
        return constants, additions
    assert method in ("any", "nodes", "gram", "ordered")
    determinant = sum(v*bits(p) for p, v in index(group).items())
    volume = sum(t*minor(phi(d), method == "nodes") for d, t in factors.items())
    before = -(-(determinant+volume)//SCALE)
    if method in ("gram", "ordered"):
        gram = 2*determinant+sum(t*gram_minor(phi(d)) for d, t in factors.items())
        # log2(4/3) is subtracted and therefore rounded up.
        initial = g*(2*SCALE-bits(3))
        gain = (length-g)*(bits(4)-bits(3)-1)
        if method == "ordered":
            gain = (length-possible_units(group))*(bits(16)-bits(11)-1)
        before = max(before, -(-(gram+gain-initial)//(2*SCALE)))
    return constants, 2*before+length-g


def bill(partition, method):
    r = prod(prod(sub) for sub in partition)
    constants = additions = 0
    for sub in partition:
        c, a = block(sub, method)
        copies = r//prod(sub)
        constants += c*copies
        additions += a*copies
    return constants, additions


@cache
def best(group, method, fee):
    rows = []
    for partition in partitions(group):
        c, a = bill(partition, method)
        rows.append((3*c+fee*a, partition, c, a))
    return min(rows)


def charge(layout, wide, fee, method, partition=None):
    group, s, fields, _, _ = layout
    # Remove only the old odd-map term, preserving each arm's shifted exit.
    original, r, _, f, _ = square(group, s, fields, fee, wide, "independent")
    previous, _ = cheapest(group, fee, "independent", ())
    if partition is None:
        price, partition, c, a = best(group, method, fee)
    else:
        c, a = bill(partition, method)
        price = 3*c+fee*a
    if method == "free":
        pairs = sum(r-r//p for p in group)
        price -= fee*(2*pairs-r+1+(1 << (len(group)-1)))
    cost = original+2*(price-previous)*f*(1 << s)
    return cost, r, s, f, partition, c, a


def report():
    layouts = list(plans())
    target, = [row for row in layouts if row[:2] == (GROUP, 2)]
    print("Layouts", len(layouts), "target index", index(GROUP))
    print("Target minor bits", [sum(t*minor(phi(d), fixed) for d, t in orders_for(GROUP).items())/SCALE
                                for fixed in (False, True)])
    print("Degree, arbitrary and specific minor bits",
          [(n, minor(n, False)/SCALE, minor(n, True)/SCALE) for n in (2, 4, 8, 16)])
    work = float(arithmetic())
    extra = float(late_bill(4*HALF)-late_bill(HALF))
    base = float(ADOPTED)-EARLY_YEARS-float(late_bill(HALF))
    scale = (44+log2(HALF))/B
    old, _ = optimum(base*scale, 1, 21)
    for wide in (1, 2):
        for fee in (.25, .5, 1):
            control = reference(wide)-11*CONTROL+fee*CONTROL*(88+36*11)
            dots = control+3.5*fee*11*CONTROL

            def prices(row):
                delta = work*(row[0]/control-1)
                best_price, depth = optimum((base+delta)*scale, 1, K)
                other, _ = optimum((base+work*(row[0]/dots-1))*scale, 1, K)
                return tuple(round(x, 3) for x in (delta+extra, best_price-old, other-old, depth))

            for method in ("unshared", "free", "any", "nodes", "gram", "ordered"):
                rows = [charge(layout, wide, fee, method) for layout in layouts]
                winner = min(rows)
                affordable = sum(row[0] < control*(1-extra/work) for row in rows)
                print("Best", wide, fee, method, affordable, prices(winner), *winner[1:])
                if wide == 2 and fee == .5:
                    for part in (((3,), GROUP[1:]), ((3,), *PARTS), None):
                        row = charge(target, wide, fee, method, part)
                        print("Target", method, prices(row), *row[4:])
                    if method == "unshared":
                        assert prices(winner)[:3] == (27497.351, 25534.518, 23784.302)
                if wide == 1 and fee == .25 and method == "free":
                    assert prices(winner)[2] == 1219.561


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable price and index checks")
    report()
