"""Check midpoint repair decisions and the price of three geometric equations."""

from collections import Counter
from decimal import Decimal as D
from itertools import product
from random import Random

from flint import arb, ctx

import gfn_wave_bisect_price as tariff
from gfn_joint_rows import joint
from gfn_rectangular_checks import component_powers
from gfn_warp_checks import COMPARE, CONVERT, DRAW, EXPORT, PRODUCT, SECOND, SPAN, SQUARE


def correct_component(seed, result, intended, components):
    """Every retained prime-power component is zero or exact and descended from a unit."""
    return all(result % power == 0 or (result % power == intended % power and seed % prime)
               for prime, power in components)


def half_traces(modulus, first, chunks, components):
    """Partition every two-transition trace at a fixed seed by number of bad transitions."""
    rows = []
    intended = []
    a, b = chunks
    for seed in range(modulus):
        mid = pow(seed, 1 << first, modulus)*pow(3, a, modulus) % modulus
        target = pow(mid, 8, modulus)*pow(3, b, modulus) % modulus
        intended.append(target)
        groups = ([], [], [])
        for sample, end in product(range(modulus), repeat=2):
            faults = int(sample != mid)+int(end != pow(sample, 8, modulus)*pow(3, b, modulus) % modulus)
            rhs0 = pow(sample, 7, modulus)*pow(seed, 1 << first, modulus)*pow(3, a+b, modulus)
            rhs1 = pow(sample, 6, modulus)*pow(seed, 2 << first, modulus)*pow(3, 2*a+b, modulus)
            ok0, ok1 = end == rhs0 % modulus, end == rhs1 % modulus
            if faults+int(not ok0)+int(not ok1) <= 2:
                assert correct_component(seed, end, target, components)
            if faults <= 1 and ok0:
                assert ok1
            groups[faults].append((sample, end, ok0, ok1))
        rows.append(groups)
    return rows, intended


def decisions(modulus, first, chunks, counts):
    components = component_powers(modulus)
    left, midpoints = half_traces(modulus, first, chunks[:2], components)
    right, endpoints = half_traces(modulus, 3, chunks[2:], components)
    seeds = range(modulus) if modulus != 35 else (0, 1, 5, 7, 11, 14, 34)
    correction = sum(c << (3-i) for i, c in enumerate(chunks))
    overrides = {n: [(a, b, c, d) for a, b, c, d in product((0, 1), repeat=4)
                     if a+b+int(c or d) <= n] for n in range(3)}
    for seed in seeds:
        clean_mid = midpoints[seed]
        clean_end = endpoints[clean_mid]
        constant = pow(seed, 8 << first, modulus)*pow(3, correction, modulus) % modulus
        for lf, traces in enumerate(left[seed]):
            for x, mid, ok_left, prefix in traces:
                if not mid or lf+int(not ok_left) > 2:
                    counts["forced early left traces"] += 1
                    continue
                for rf in range(3-lf):
                    for y, end, ok_right, local in right[mid][rf]:
                        acc = x**4*mid**2*y % modulus
                        global_ok = end == constant*pow(acc, 6, modulus) % modulus
                        if prefix:
                            assert global_ok == local
                        for a, b, c, d in overrides[2-lf-rf]:
                            if not (ok_left ^ a):
                                counts["restart"] += 1
                                continue
                            if not (ok_right ^ b):
                                counts["right after first row"] += 1
                                assert correct_component(seed, mid, clean_mid, components)
                            elif end and (global_ok ^ c):
                                counts["commit"] += 1
                                assert correct_component(seed, end, clean_end, components)
                            elif prefix ^ d:
                                counts["right after diagnosis"] += 1
                                assert correct_component(seed, mid, clean_mid, components)
                            else:
                                counts["left after diagnosis"] += 1
                                assert correct_component(mid, end, endpoints[mid], components)
                                if mid != clean_mid or not end:
                                    counts["full clean repair"] += 1
                                    assert lf+rf+a+b+int(c or d) >= 2
                                else:
                                    counts["splice"] += 1
                                    assert correct_component(seed, end, clean_end, components)


def examples():
    """Two damaged transitions can require a full repair or defeat an extra false diagnosis."""
    for values, modulus, left_pass, right_pass in (
        ((1, 3, 3, 2, 4), 7, True, True),
        ((1, 1, 5, 0, 0), 25, False, True),
        ((1, 1, 1, 3, 3), 7, True, True),
    ):
        seed, x, mid, y, end = values
        faults = sum(pow(a, 8, modulus) != b for a, b in zip(values, values[1:]))
        assert faults+int(not left_pass) == 2
        assert (seed**8*x**7 % modulus == mid) == left_pass
        assert (mid**8*y**7 % modulus == end) == right_pass
        assert (seed**16*x**6 % modulus == mid) == (mid == 1)
        assert end != 1 and (not end or (x**4*mid**2*y)**6 % modulus != end)
        if mid == 1:
            assert end == 3  # Changing the prefix diagnosis for free would splice this.
    print("Two-fault full repairs and extra-fault false splice", 2, 1)


def check_path(mode, attempts, tickets, discounted, missed):
    """Attribute each cheap half to one retry, including stops and quarantine."""
    assert discounted+missed == tickets
    assert len(attempts) == tickets+1
    assert sum(attempts) <= 2*(tickets+1)-discounted
    if tickets == 7:
        return 1
    # A failed original left costs one half. It earns the discount on its outgoing ticket.
    # Repairs earn their discount on entry. A left repair can instead need both halves.
    result = 1
    if mode == "original":
        result += check_path(mode, attempts[:-1]+(1, 2), tickets+1, discounted+1, missed)
    if mode != "right":
        result += check_path("left", attempts+(1,), tickets+1, discounted+1, missed)
        result += check_path("right", attempts+(2,), tickets+1, discounted, missed+1)
    result += check_path("right", attempts+(1,), tickets+1, discounted+1, missed)
    return result


def sizes(width):
    n, remainder = divmod(SPAN-1, width)
    first = remainder+1
    right = round(SPAN/(2*width))
    lengths = (first,)+(width,)*n
    split = len(lengths)-right
    assert min(lengths) >= 29 and min(split, right) >= 2
    assert max(sum(lengths[:split]), sum(lengths[split:])) <= 524801
    return lengths, split


def physical_checks():
    """Use the cached scan on the actual chunk widths, and literal modular powers as oracle."""
    rng = Random(202612212017)
    checks = 0
    for width, mixed in ((1584, True), (1537, False), (1825, True), (1794, False)):
        lengths, split = sizes(width)
        for modulus, seed in ((1009, 3), (25, 5), (35, 7)):
            chunks = [rng.getrandbits(b) if mixed else 0 for b in lengths]
            states = [seed]
            for bits, chunk in zip(lengths, chunks, strict=True):
                states.append(pow(states[-1], 1 << bits, modulus)*pow(3, chunk, modulus) % modulus)
            for start, stop in ((0, split), (split, len(lengths)), (0, len(lengths))):
                for row in (0, 1):
                    acc, correction = 1, 0
                    for i in range(start, stop):
                        correction = (correction << row)+chunks[i]
                        if i > start:
                            acc = pow(acc, 1 << row, modulus)*states[i] % modulus
                    shift = lengths[start]+row*(stop-start-1)
                    rhs = joint(acc, states[start], row, shift, width, correction, modulus, True)
                    assert rhs == states[stop]
                    checks += 1
    print("Physical-width row checks", checks)


def equation_price(width, row, lengths, cache, mixed):
    """Build a run cache and replay each scan position, charging the first operand as a copy."""
    assert cache <= width-row
    top = lengths[0]+row*(len(lengths)-1)
    correction = 0
    if mixed:
        for b in lengths:
            correction = (correction << row)+(1 << b)-1
    copy_count, extra = divmod(width-row, cache)
    factors = [width-i*cache for i in range(1, copy_count+1)]
    factors.extend(range(row, row+extra))
    factors.append(top)
    squares = cache-1+max(max(factors), correction.bit_length()-1)
    products = cache.bit_length()-1+cache.bit_count()-1+len(factors)-1
    products += int(correction.bit_length()-1 >= max(factors))
    return squares*SQUARE+products*PRODUCT


def prices():
    premiums = []
    for width, mixed, runs, cap in ((1584, True, (48, 48, 56), 91_165_000_000),
                                    (1537, False, (512, 48, 512), 85_357_000_000)):
        lengths, split = sizes(width)
        n = len(lengths)-1
        a, b, c = runs
        price = equation_price(width, 0, lengths[:split], a, mixed)
        price += equation_price(width, 0, lengths[split:], b, mixed)
        price += equation_price(width, 1, lengths, c, mixed)
        price += 11*SECOND+5*COMPARE+(n+2)*(CONVERT+EXPORT)+(n+1)*DRAW
        price += (n-1)*SQUARE+(2*n+2)*PRODUCT
        assert price <= cap
        print("Width, left, right, clean check ns", width, sum(lengths[:split]), sum(lengths[split:]), price)
        premiums.append(D(cap-(78_277_509_747 if mixed else 72_986_281_359))/SECOND)
    per_half = (SPAN-524801)*D(".00648008869930816857")
    for plan, (jobs, moved, retries, baseline) in zip(tariff.PLANS, (
        (1569433, 8194941, 3126441, "112680.937742671"),
        (1585300, 8244645, 3157973, "113804.353259266"),
        (1562424, 8166905, 3112512, "112623.480311638"),
        (1578221, 8223408, 3143905, "113741.961589312"),
    ), strict=True):
        assert (jobs, moved, retries, baseline) == (plan.jobs, plan.blocks, plan.retries, plan.years)
        extra = (310*jobs-8*moved)*premiums[0]+(6*jobs+8*moved)*premiums[1]
        saved = ((retries-155000)*per_half-160*retries-extra)/31557600
        assert saved > 90
        print("Jobs, saved years before any further fixed charges, new total", jobs, round(saved, 9),
              round(D(baseline)-saved, 9))
        with ctx.workprec(192):
            stress(plan, saved, per_half)


def stress(plan, saving, credit):
    """Deduct the full cost and risk of a higher incident rate from the existing score."""
    slots = 65
    alarm = arb("1.8699203787435258e-10")
    blocked = 7*slots
    assert 100_000+16*slots < tariff.EXCEPTIONS
    assert 3_045_904+3*33+4*2_911_280 < tariff.YEAR//2
    assert 4625+160+tariff.PREMIUM*(SPAN*tariff.SLOW+80+3*33) < 12_500
    for percent, more in ((5, 165_000), (8, 260_000), (10, 325_000)):
        scale = arb(100+percent)/100
        x, y = scale*arb(".00622298"), scale*arb(".000169825")
        assert y < x and y*y/2 < x**3/6
        p = 1-(-x).exp()+alarm
        q = x**3/6+alarm
        retries = plan.retries+more
        attempts = 318*plan.jobs+retries
        risk = 318*q*sum(p**j for j in range(8))+318*plan.jobs*p**8
        risk += tariff.bernstein(attempts, slots+1, q)
        for originals, cap in ((318*plan.jobs, retries), (81*plan.jobs, plan.slow),
                               (plan.jobs, 12_000), (2*plan.jobs, tariff.TAILS)):
            risk += tariff.bernstein(originals+cap, cap-blocked+1, p)
        risk += tariff.bernstein(attempts, 20_001, x**2/2+alarm)
        risk += tariff.bernstein(retries, 30_001, p)
        risk += tariff.bernstein(attempts, 100_001, y+alarm)
        score = arb(plan.score)-risk-arb("1e-18")
        net = saving-(12_500-credit)*more/tariff.YEAR-D(slots-41)/2
        assert score > arb(".5") and (net > 0) == (percent < 10)
        print("Stress %, full risk, score, net years, total", percent, risk.str(10), score.str(12),
              round(net, 6), round(D(plan.years)-net, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable midpoint assertions")
    counts = Counter()
    for modulus, (first, chunks) in product((7, 8, 25, 10, 35), ((3, (0, 0, 0, 0)), (2, (1, 3, 7, 4)))):
        decisions(modulus, first, chunks, counts)
    assert counts["full clean repair"] and counts["splice"]
    print("Original branches", dict(counts))
    examples()
    print("Ticket prefixes through 8 attempts", check_path("original", (2,), 0, 0, 0))
    physical_checks()
    prices()
