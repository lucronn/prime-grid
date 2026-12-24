"""Unit-weighted raw squares on independent and coupled quadratic Euler grids."""

from array import array
from math import gcd, isqrt

import numpy as np
from flint import arb, ctx

import gfn_family_four_dual_norm as grid
import gfn_family_four_paired_power as power
import gfn_family_four_sign_range as ranges
from gfn_family_four_paired_power import N, Q


HIGH = 1_087_000
WEIGHTS = ((1, 0), (-1, 1), (3, -2))
BLOCK = 1 << 19


def unit(k, inverse=False):
    """Return coefficients of (sqrt(2)-1)^k or the inverse (sqrt(2)+1)^k."""
    c, d = WEIGHTS[k]
    return (abs(c), abs(d)) if inverse else (c, d)


def bounds():
    ranges.bounds()
    eta = 1+arb(2).sqrt()
    assert (1000*ranges.WIDTH)**2*HIGH**32 > 2*(995*Q)**2*eta**4
    assert 1000*ranges.WIDTH*992960**16 > 995*Q
    assert arb(16).log()+2*grid.M*arb(2*HIGH).log() < 99_999_999*arb(10).log()
    norm = arb(2*HIGH**8)/grid.H_MIN**8
    remainder = 3*Q*norm**3/(1-norm)
    assert norm < 1 and remainder < arb(2)**-100
    for k in range(3):
        a, b = unit(k)
        u, v = unit(k, inverse=True)
        assert a*u+2*b*v == 1 and a*v+b*u == 0
    print("Unit grid upper root, reciprocal bound, remainder", HIGH, norm.str(12), remainder.str(12))


def guard(a, b, k, paired):
    """Squared leading cost and predecessor debit for Delta=a+b sqrt(2)."""
    c, d = a*a+2*b*b, 2*a*b
    u, v = unit(k)
    leading = (u*c+2*v*d)**2+2*(u*d+v*c)**2
    width = ranges.PAIRED if paired else ranges.WIDTH
    predecessor = (abs(u)+2*abs(v))*N*(2*(a+2*b)+1)
    return (1000*width)**2*leading, 1000*predecessor*(2 if paired else 1)


def accepts(a, b, k, paired):
    squared, debit = guard(a, b, k, paired)
    credit = 995*Q-debit
    return credit > 0 and squared < credit**2


def fits(x, y, k, paired=False):
    """Range test only, using the physical input alpha=x+y sqrt(2)."""
    return accepts(*grid.eighth(int(x), int(y)), k, paired)


def cutoff(a, b, k, paired):
    """Largest scalar for this direction and weight, including the predecessor."""
    squared, _ = guard(a, b, k, paired)
    high = (995*Q)**2//squared
    for _ in range(5):
        high = isqrt(high)
    if not accepts(a*high**8, b*high**8, k, paired):
        high -= 1
    assert high >= 0 and accepts(a*high**8, b*high**8, k, paired)
    assert not accepts(a*(high+1)**8, b*(high+1)**8, k, paired)
    return high


def inventory():
    """Columns x, y, first sufficient independent k, first coupled k (3 if absent)."""
    smallest = isqrt(isqrt(grid.H_MIN//4))+1
    largest = (HIGH**2-grid.H_MIN)//(2*HIGH)
    rows = array("I")
    for a in range(1, HIGH//smallest+1):
        delta = 1 if a % 2 else 2
        step = 2 if a % 2 else 1
        b_max = isqrt((HIGH-smallest*a)**2//(2*smallest**2))
        for b in range(1, b_max+1):
            if gcd(a, b) != 1:
                continue
            norm = abs(a*a-2*b*b)
            first = max(isqrt(norm//(delta*delta)), isqrt((grid.H_MIN-1)//norm))+1
            first += first % step
            if first > largest:
                continue
            radial = ranges.radial_limit(a, b, HIGH)
            if radial < first:
                continue
            u, v = grid.eighth(a, b)
            single = [cutoff(u, v, k, False) for k in range(3)]
            last = max(single)
            assert last <= radial
            if last < first:
                continue
            coupled = [cutoff(u, v, k, True) for k in range(3)]
            assert all(p <= s for p, s in zip(coupled, single, strict=True))
            i = j = 0
            for s in range(first, last+1, step):
                while s > single[i]:
                    i += 1
                while j < 3 and s > coupled[j]:
                    j += 1
                rows.extend((s*a, s*b, i, j))
    assert rows.itemsize == 4
    return np.frombuffer(rows, dtype=np.uint32).reshape(-1, 4)


def screen(rows):
    live = np.empty((2, len(rows)), dtype=bool)
    for lo in range(0, len(rows), BLOCK):
        block = slice(lo, lo+BLOCK)
        live[:, block] = ranges.screen(rows[block])
    return live


def distinct(values):
    """Sort a temporary array in place to keep the count's memory bounded."""
    values.sort()
    return int(np.count_nonzero(values[1:] != values[:-1]))+int(values.size > 0)


def census(rows, live):
    heights = np.empty(len(rows), dtype=np.int64)
    positive = np.empty(len(rows), dtype=bool)
    for lo in range(0, len(rows), BLOCK):
        block = slice(lo, lo+BLOCK)
        x, y = rows[block, :2].astype(np.int64).T
        assert not (x % 2).any()
        norm = x*x-2*y*y
        heights[block] = np.abs(norm)
        positive[block] = norm > 0
        assert np.array_equal(positive[block], x > y)
    assert heights.min() >= grid.H_MIN and heights.max() < 992960**2
    assert np.all(rows[:, 2] <= rows[:, 3])
    assert distinct((rows[:, 0].astype(np.int64) << 32) | rows[:, 1]) == len(rows)
    results = {}
    for column, name in ((2, "independent"), (3, "coupled")):
        for k in range(3):
            selected = rows[:, column] <= k
            result = ranges.report(f"{name} through {k}", selected, live)
            if k:
                extra = ranges.report(f"{name} added {k}", rows[:, column] == k, live)
                previous = results[name, k-1]
                assert all(a+b == c for a, b, c in zip(previous, extra, result, strict=True))
            active = selected & live.any(axis=0)
            print(name, k, "surviving heights", distinct(heights[active]))
            positive_jobs = int(live[:, selected & positive].sum())
            print(name, k, "signed survivors by norm + / -", positive_jobs, result[3]-positive_jobs)
            results[name, k] = result
    assert results["independent", 0] == (1_922_496, 684328, 683742, 1368070, 483233)
    assert results["coupled", 0] == (561296, 200325, 199476, 399801, 141351)
    return results


def labels(rows, live):
    """Reproducible opposite-orientation examples for the arithmetic comparison."""
    x, y, first, paired = rows.T
    both = live.all(axis=0)
    samples = []
    for k, pair_k in ((1, 1), (2, 2), (2, 3)):
        selected = both & (first == k) & (paired == pair_k)
        for side in (x > y, x < y):
            i = np.flatnonzero(selected & side)[0]
            u, v = int(x[i]), int(y[i])
            for coupled, minimal in ((False, k), (True, pair_k)):
                passed = [j for j in range(3) if fits(u, v, j, coupled)]
                assert (min(passed) if passed else 3) == minimal
            print("Intact example, independent k, paired k, x, y", k, pair_k, u, v)
            samples.append((k, pair_k, u, v))
    return samples


def sign_action(values, a, b):
    """Multiply by a+bW with W²=2 in one sign projection."""
    return [a*x+b*y for x, y in zip(values, power.root_action(values), strict=True)]


def sign_carry(raw, a, b, draws):
    """Two-term carry in one sign quotient, with b already signed."""
    den = a*a-2*b*b
    first = sign_action(raw, a, -b)
    second = sign_action(power.shift(first, 1), a, -b)
    scale = den**2*131072
    z = [((den*r+w)*131072+mid*den**2)//scale
         for r, w, mid in zip(first, second, draws, strict=True)]
    return [x-y+t for x, y, t in zip(raw, sign_action(z, a, b), power.shift(z, 1), strict=True)]


def diagonal(left, right):
    """In characteristic two the square of T is one and cross terms vanish."""
    n = len(left)
    bits = [0]*n
    for i, (a, b) in enumerate(zip(left, right, strict=True)):
        bits[2*i % n] ^= (a ^ b) & 1
    return bits


def check_raw(raw, parity):
    assert max(map(abs, raw))*1000 < 995*Q
    assert all((x-y) % 2 == 0 for x, y in zip(raw, parity, strict=True))


def trajectories(samples):
    """Reduced Euler powers, including both signs of every admissible representation."""
    rng = np.random.default_rng(20261223560)
    projections = mixed = endpoints = faults = 0
    for k, paired, x, y in [(0, 0, 924000, 5000), *samples]:
        a, b = grid.eighth(x, y)
        u, v = unit(k)
        e, f = unit(k, inverse=True)
        for m in (8, 16):
            n = m//2
            zero, one = [0]*n, [1]+[0]*(n-1)
            generators = power.components(x, y, m)
            exponents = [(p-1)//2 for _, _, p in generators]
            draws = (2*rng.integers(0, 65536, size=(4, n))+1).tolist()
            targets = [1, 1]
            signs = [sign_action(one, e, -s*f) for s in power.SIGNS]
            left, right = power.pair_action(one, zero, e, f)
            for j in reversed(range(max(t.bit_length() for t in exponents))):
                bits = [(t >> j) & 1 for t in exponents]
                if paired == k:
                    first, second = power.pair_action(*power.square(left, right, 1), u, v)
                    low, high = power.pair_action(diagonal(left, right), zero, u, v)
                    check_raw(first, low)
                    check_raw(second, high)
                    d, c = 1+sum(bits), bits[0]-bits[1]
                    mixed += int(c != 0)
                    left = [d*r+c*s for r, s in zip(first, second, strict=True)]
                    right = [d*s+c*r for r, s in zip(first, second, strict=True)]
                    left, right = power.alternate_carry(left, right, a, b, draws[2:])
                for i, sign in enumerate(power.SIGNS):
                    factor = 3 if bits[i] else 1
                    targets[i] = targets[i]**2*factor % generators[i][2]
                    raw, _ = power.square(signs[i], zero, 1)
                    raw = sign_action(raw, u, -sign*v)
                    check_raw(raw, sign_action(diagonal(signs[i], zero), u, -sign*v))
                    signs[i] = sign_carry([factor*r for r in raw], a, -sign*b, draws[i])
                    encoded = [power.project(signs[i], zero, a, b)]
                    if paired == k:
                        encoded.append(power.alternate_value(left, right, a, b, sign))
                    for r, s in encoded:
                        restored = u*r+2*v*s, u*s+v*r
                        assert power.agrees(restored, generators[i], targets[i])
                        projections += 1
                        if k and j == 0:
                            assert not power.agrees((r, s), generators[i], targets[i])
                            faults += 1
            for (_, _, p), exponent, target in zip(generators, exponents, targets, strict=True):
                assert target == pow(3, exponent, p)
                endpoints += 1
    assert mixed and faults
    print("Weighted projections, paired mixed bits, powers, omitted final units",
          projections, mixed, endpoints, faults)


def prices(results):
    """Independent-outcome sensitivity only, at matched depth-proportional probability."""
    base = ranges.BASE_JOBS
    quota = (85*base+85)//86
    p0 = 1-(-arb(2).log()/base).exp()
    p1 = p0*86/85
    rate = -(1-p1).log()
    assert quota == 1_522_712 and (quota-1)*rate < arb(2).log() < quota*rate
    limit = arb(base)/quota
    print("Quota, old and new p, saving, break-even and 1% price",
          quota, p0.str(14), p1.str(14), (1-1/limit).str(12), limit.str(12),
          (limit*99/100).str(12))
    for k in range(3):
        stock = results["independent", k][3]
        pairs = results["coupled", k][4]
        kept = stock*36//86
        joint = 2*(pairs*36//86)
        separate = 2*(pairs*36**2//86**2)
        full = 1-(-rate*kept).exp()
        needed = 1-(-arb(2).log()/kept).exp()
        print("Through k, stock retention needed, retained jobs, gross, minimum p / p1",
              k, (arb(quota)/stock).str(11), kept, full.str(11), (needed/p1).str(11))
        print("Paired jobs if joint or independent retention", joint, separate)


def main():
    ctx.prec = 160
    bounds()
    rows = inventory()
    live = screen(rows)
    results = census(rows, live)
    trajectories(labels(rows, live))
    prices(results)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable all guard and census checks")
    main()
