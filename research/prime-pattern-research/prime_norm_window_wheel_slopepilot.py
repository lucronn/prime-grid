"""Matched common-slope queries with the existing exact sphere walker."""

from collections import Counter
from dataclasses import replace
from itertools import product
from random import Random
from time import process_time_ns

from prime_norm_window_blocks import mixed_basis, sphere
from prime_norm_window_wheel_bandpilot import coefficients, fixture, norm
from prime_norm_window_wheel_emptybox import Input, origin, rows


METHODS = ("sphere", "repeat", "share")


def reader(data, panels, method):
    stats = Counter()
    coeffs, bounds, modulus, _, step = data.query()
    source = (*coeffs[1:], -step)
    center = tuple((lo+hi)//2 for lo, hi in bounds)
    widths = tuple(hi-c for c, (_, hi) in zip(center, bounds))
    shift = sum(a*c for a, c in zip(source, center))
    results, parity = set(), set()
    tests = direct = None
    for panel, (digit, offset, seed) in enumerate(panels):
        constant = coeffs[0]-digit
        target = data.r**2*(offset+5*seed)-constant
        if method != "sphere":
            if tests is None or method == "repeat":
                tests = rows(coeffs, bounds, modulus, step)
                stats["reductions"] += 1
            if any((k*target-low) % modulus > width for width, k, low in tests):
                stats["rejected"] += 1
                continue
        if direct is None:
            direct = mixed_basis(source, modulus, widths)
            stats["bases"] += 1
        stats["calls"] += 1
        for delta in sphere(direct, target-shift, stats):
            point = tuple(d+c for d, c in zip(delta, center))
            if not all(lo <= x <= hi for x, (lo, hi) in zip(point, bounds)):
                stats["outside"] += 1
                continue
            energy = constant+sum(a*x for a, x in zip(coeffs[1:], point))
            if not 0 <= energy < modulus:
                stats["aliases"] += 1
                continue
            x, y, xx, xy, yy, i = point
            assert energy == data.r**2*(offset+5*((seed+data.slope*i) % data.period))
            assert (panel, point) not in results
            results.add((panel, point))
            if (xx, xy, yy) == (x*x, x*y, y*y):
                parity.symmetric_difference_update({(panel, i)})
                stats["sites"] += 1
    stats["linear"] = len(results)
    return results, parity, stats


def paired(data, panels, totals, order, expected=None):
    baseline = None
    for method in order:
        start = process_time_ns()
        found, parity, counts = reader(data, panels, method)
        counts["ns"] = process_time_ns()-start
        counts["panels"] = len(panels)
        totals[method].update(counts)
        if baseline is None:
            baseline = found, parity
        assert baseline == (found, parity)
        if expected is not None:
            assert {point for panel, point in found} == expected
    return baseline


def report(label, totals):
    print(label)
    reference = totals["sphere"]["ns"]
    for method, stats in totals.items():
        print(method, dict(stats), "speed", round(reference/stats["ns"], 5), flush=True)


def empty_stats():
    return {name: Counter() for name in METHODS}


def tiny():
    totals = empty_stats()
    for u, period, z0 in product((16, 32), (7, 11), (3, 7, 11)):
        start = 12*u*u+17+u
        offset = ((1+z0 % 4-17-72*start)*pow(288*u*u, -1, 5)) % 5
        seed, slope = (z0+4) % period, (3*z0+2) % period
        data = Input(u, z0, period, start, seed, slope, offset, 1)
        _, _, expected = fixture(u, z0, period, start, seed, slope, offset, 1)
        paired(data, [(0, offset, seed)], totals, METHODS, expected)
    assert totals["sphere"]["aliases"] and totals["sphere"]["outside"]
    report("tiny", totals)


def plant(data, panels):
    coeffs, bounds, modulus, _, _ = data.query()
    _, (ox, oz, p, q, s, t) = coefficients(data.u, data.z0, data.start)
    used = {digit for digit, _, _ in panels}
    x0 = 85*bounds[0][1]//100
    rank = data.ranks//2
    for dx, y in product(range(12), range(5)):
        x = x0-dx
        value = norm(ox+data.u*(p*x+s*y), oz+data.u*(q*x+t*y))
        energy, residue = divmod(value-data.start, data.u**2)
        assert residue == 0 and energy == coeffs[0]+sum(
            a*v for a, v in zip(coeffs[1:], (x, y, x*x, x*y, y*y)))
        word, digit = divmod(energy, data.r**2)
        if digit in used or not 0 <= energy < modulus or (17+72*value) % 5 == 0:
            continue
        seed = (word//5-data.slope*rank) % data.period
        changed = list(panels)
        changed[8] = digit, word % 5, seed
        assert value == data.start+data.u**2*(digit+data.r**2*(
            word % 5+5*((seed+data.slope*rank) % data.period)))
        return changed, (8, (x, y, x*x, x*y, y*y, rank))
    raise AssertionError("no legal plant in the registered patch")


def batches():
    rng = Random(316)
    for b in (6, 10, 14, 18):
        u, r = 1 << (9*b+45), 1 << b
        period, start, _ = origin(u, r)
        for z0 in (u//7, 3*u//11):
            data = Input(u, z0, period, start, 0, rng.randrange(period), 0, 0, r, 471080)
            inverse = pow(72*(u*r)**2, -1, 5)
            panels = []
            for digit in rng.sample(range(r*r), 17):
                origin_c = start+digit*u*u
                offset = ((rng.randrange(1, 5)-17-72*origin_c)*inverse) % 5
                panels.append((digit, offset, rng.randrange(period)))
            companion, hit = plant(data, panels)
            coeffs = data.query()[0]
            for digit, offset, seed in panels+companion:
                other = replace(data, start=start+digit*u*u, offset=offset, seed=seed)
                actual = other.query()[0]
                assert actual == (coeffs[0]-digit, *coeffs[1:])
                assert (17+72*(other.start+(r*u)**2*offset)) % 5
            yield data, panels, companion, hit


def scaled():
    cases = list(batches())
    for reverse in (False, True):
        plain, planted = empty_stats(), empty_stats()
        for i, (data, panels, companion, hit) in enumerate(cases):
            split = i % 3
            order = METHODS[split:]+METHODS[:split]
            if reverse:
                order = order[::-1]
            paired(data, panels, plain, order)
            found, parity = paired(data, companion, planted, order[::-1])
            assert hit in found and (8, data.ranks//2) in parity
        report("ordinary reverse" if reverse else "ordinary", plain)
        report("planted reverse" if reverse else "planted", planted)
        cases.reverse()


if __name__ == "__main__":
    tiny()
    scaled()
