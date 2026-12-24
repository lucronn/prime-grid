"""Try quartic multipliers on both sides of the physical Jacobi input pair."""

from bisect import bisect_left
from collections import Counter
from itertools import combinations
from fractions import Fraction as F
from math import isqrt, prod

import numpy as np

from gfn_discovery_interval_repair import roots
from gfn_discovery_lift_inputs import FIXED, N, generator, jacobi, legendre, rounding_cell
from gfn_discovery_parity_check import Plan
from gfn_discovery_parity_grid import VARIABLE
from gfn_discovery_quarter_mask import (
    branch_factor, energy, multiply, norm_adjoint, rotate, second,
)


CENTER = 140
OFFSET = 760_000
SLOPE = 100
NOISE = 2200


def rows(q, n, count):
    """Signed four-term row of the Jacobi input at every selected position."""
    g = generator(q, n)
    step = pow(g, n, q)
    jump = pow(g, n//4, q)
    first = 1
    out = []
    for _ in range(count):
        start = first
        fiber = []
        for _ in range(4):
            x = start
            total = 0
            for j in range((q-1)//n):
                term = legendre(1-x, q)
                total += -term if j & 1 else term
                x = x*step % q
            fiber.append(total)
            start = start*jump % q
        a, b, c, d = fiber
        row = (a, -d, -c, -b)
        for _ in range(4):
            out.append(row)
            row = rotate(row)
        first = first*g % q
    return np.array(out, dtype=np.int32)


def matrix(w):
    """Multiplication by w, with row vectors on the left."""
    r = [w]
    for _ in range(3):
        r.append(rotate(r[-1]))
    return np.array(r, dtype=np.int32)


def grid(bound):
    return np.indices((2*bound+1,)*4, dtype=np.int32).reshape(4, -1).T-bound


def centers():
    x = grid(isqrt(CENTER))
    # Rotate the largest absolute entry to the first position with positive sign.
    allowed = (x[:, 0] > 0) & (x[:, 0] == np.abs(x).max(axis=1))
    return x[allowed & ((x*x).sum(axis=1) <= CENTER)]


def offsets():
    blocks = []
    for p in FIXED:
        for root in roots(p):
            f = branch_factor(p, root)
            norm, adjoint = norm_adjoint(f)
            assert norm == p
            cap = isqrt(OFFSET*energy(adjoint))//p
            assert cap <= 6 and energy(f) < 50_000
            z = grid(cap)
            z = z[len(z)//2+1:]  # Use one of each pair of opposite signs.
            candidate = z @ matrix(f)
            v = candidate[(candidate*candidate).sum(axis=1) <= OFFSET]
            assert np.all((v @ np.array([pow(root, j, p) for j in range(4)])) % p == 0)
            blocks.append(v)
    return np.concatenate(blocks)


def parameter_bounds(p, q):
    """Relax the exact field partition, sharing the easiest bounds across primes."""
    assert p.s % q == 0 and p.t == prod(FIXED)
    factors = sorted(v for v, *_ in p.fields if v != q)
    assert len(factors) == 10 and len(set(factors)) == 10
    c = p.radix
    b_min = prod(factors[:4])
    a_min = prod(factors[:5])
    a_max = prod(factors[-5:])
    eps = F(4001, 10**12)
    slope = F(1, 2**24)
    # The two signed inputs have average energy bounded by .26 n C².
    assert F(26*N*c*c, 100*q*a_min*a_min) < CENTER+1
    assert F(N*c*c, q*a_min*a_min)*(slope*F(51, 100)+eps)**2 < 1
    assert F(N*c*c, q*b_min*b_min)*(slope*F(51, 100)+eps)**2 < OFFSET
    assert SLOPE*b_min > slope*a_max
    assert NOISE*b_min > eps*c
    assert CENTER**2 < min(FIXED)
    assert F(51, 100)**2 > F(26, 100)
    # At most five factors can fit on the center side and four on the offset.
    assert q*prod(factors[:6])**2 > F(26*N*c*c, 100)
    limit_x = c//a_min
    limit_y = int((F(1, 2**25)+eps)*c/b_min)
    assert max(limit_x, limit_y) < 2**15
    print("d, q, maximum center and offset row magnitudes", p.d, q, limit_x, limit_y)
    return factors, b_min, limit_x, limit_y


def controls():
    n, q = 32, 193
    a = jacobi(q, n, generator(q, n))
    w = (5, -2, 1, 3)
    observed = rows(q, n, n//4) @ np.array(w)
    expected = [multiply(tuple(a[j::n//4]), w) for j in range(n//4)]
    assert np.array_equal(observed, np.ravel(expected))
    assert sum(int(x)**2 for x in observed) == q*energy(w)
    assert not np.array_equal(observed, np.abs(rows(q, n, n//4)) @ np.array(w))


def cell_masks(radix, factors, b_min, maximum):
    """For each center magnitude build suffix masks in order of admissible offset."""
    choices = [prod(part) for part in combinations(factors, 5)]
    lookup = []
    for t in range(maximum+1):
        thresholds = []
        for i, a in enumerate(choices):
            x = a*t
            if x > radix:
                continue
            # The midpoint in this binade gives a necessary inequality,
            # including at its lower endpoint where the prior cell is finer.
            allowed = NOISE
            if x:
                e = x.bit_length()-radix.bit_length()
                if (x << -e) < radix:
                    e -= 1
                scale = 1 << (23-e)
                distance = abs(2*((x*scale) % radix)-radix)
                allowed += distance//(2*scale*b_min)
            thresholds.append((allowed, i))
        thresholds.sort()
        cuts = [bound for bound, _ in thresholds]
        suffix = [0]*(len(cuts)+1)
        for j in reversed(range(len(cuts))):
            suffix[j] = suffix[j+1] | (1 << thresholds[j][1])
        lookup.append((cuts, suffix))
    return lookup


def survivors(x, y, noise):
    """For small center projections, intersect relaxed masks of possible offsets."""
    thresholds = (0, 2, 4, 8, 16, 24, 32)
    masks = {}
    for k in thresholds:
        packed = np.packbits(y <= SLOPE*k+noise, axis=0, bitorder="little")
        masks[k] = [int.from_bytes(row, "little") for row in packed.T.copy()]
    pairs = []
    for i, base in enumerate(x):
        selected = (1 << len(y))-1
        previous = -1
        for k in thresholds:
            for j in np.flatnonzero((base > previous) & (base <= k)):
                selected &= masks[k][j]
                if not selected:
                    break
            if not selected:
                break
            previous = k
        while selected:
            bit = selected & -selected
            pairs.append((i, bit.bit_length()-1))
            selected ^= bit
    return pairs


def project(vectors, panel, limit):
    chunks = []
    entries = []
    for start in range(0, len(vectors), 1024):
        part = vectors[start:start+1024]
        block = part @ panel.T
        np.abs(block, out=block)
        keep = block.max(axis=1) <= limit
        chunks.append(block[keep].astype(np.int16))
        entries.append(part[keep])
    return np.concatenate(chunks), np.concatenate(entries)


def restore_scales(p, q, factors, remaining, x, y, offsets_list):
    choices = [prod(part) for part in combinations(factors, 5)]
    compatible = live = direct = 0
    for i, j, mask in remaining:
        f = tuple(int(z) for z in offsets_list[j])
        norm, _ = norm_adjoint(f)
        fixed, = [r for r in FIXED if norm % r == 0]
        for k, a in enumerate(choices):
            if not mask & (1 << k) or a % fixed == 0:
                continue
            compatible += 1
            b = p.s*p.t//(q*fixed*a)
            assert a*b*q*fixed == p.s*p.t
            worst = 0
            for center, delta in zip(x[i], y[j], strict=True):
                c, v = a*int(center), b*int(delta)
                if c+v > p.radix:
                    break
                # Scale both sides by twice the local binade denominator.
                scale = 1 << 149
                if c:
                    e = c.bit_length()-p.radix.bit_length()
                    if (c << -e) < p.radix:
                        e -= 1
                    scale = 1 << (23-e)
                distance = abs(2*((c*scale) % p.radix)-p.radix)
                excess = 2*scale*v-distance
                if excess*10**12 > 4001*p.radix*2*scale:
                    break
                worst = max(worst, excess)
            else:
                live += 1
                direct += worst == 0
    print("Compatible allocations, live and direct survivors", compatible, live, direct)
    assert live == direct == 0


def search(p, q, g, f):
    factors, b_min, limit_x, limit_y = parameter_bounds(p, q)
    panel = rows(q, N, 192)
    zeros = panel[panel[:, 0] == 0, 1:]
    a, b, c = zeros[:3].tolist()
    det = (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0])
           + a[2]*(b[0]*c[1]-b[1]*c[0]))
    assert det
    print("Rows with zero first term, first three, determinant",
          len(zeros), zeros[:3].tolist(), det)
    x, _ = project(g, panel, limit_x)
    y, offsets_list = project(f, panel, limit_y)
    print("Lists after row caps", len(x), len(y))
    pairs = survivors(x, y, NOISE)
    print("Relaxed pairs with carry error", len(pairs))
    if not pairs:
        return
    lookup = cell_masks(p.radix, factors, b_min, limit_x)
    if p.d == 538:
        scale = p.s//q*FIXED[0]
        choices = [prod(part) for part in combinations(factors, 5)]
        bit = 1 << choices.index(scale)
        for t in (1, 2, 17, 442, 470):
            radius = rounding_cell(F(t*scale, p.radix))
            cap = NOISE+int(radius*p.radix/b_min)
            cuts, suffix = lookup[t]
            assert cap >= t and suffix[bisect_left(cuts, cap)] & bit
            assert not suffix[bisect_left(cuts, cap+1)] & bit
    # Check first the coordinates with the largest perturbations.
    priority = np.argsort(y, axis=1)[:, ::-1]
    remaining = []
    for i, j in pairs:
        mask = (1 << 252)-1
        for row in priority[j]:
            magnitude = int(y[j, row])
            cuts, suffix = lookup[x[i, row]]
            mask &= suffix[bisect_left(cuts, magnitude)]
            if not mask:
                break
        if mask:
            remaining.append((i, j, mask))
    print("Pairs surviving shared-center rounding cells", len(remaining))
    restore_scales(p, q, factors, remaining, x, y, offsets_list)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    controls()
    centers_list, offsets_list = centers(), offsets()
    print("Center and offset lists before digit checks", len(centers_list), len(offsets_list))
    search(second(), 985_661_441, centers_list, offsets_list)
    example = Plan(list(VARIABLE[11:16]), list(FIXED), 548, Counter())
    search(example, 998_244_353, centers_list, offsets_list)
