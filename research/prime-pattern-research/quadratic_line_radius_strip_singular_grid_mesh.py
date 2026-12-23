"""Rank after eliminating unqueried parents and exact-order affine checks."""

from collections import Counter

from quadratic_line_radius_strip_singular_grid_fold import channels, projected, small_seeds
from quadratic_line_radius_strip_singular_grid_nineform import residue_rows
from quadratic_line_radius_strip_singular_grid_quartet import BASES, TAGS, heights
from quadratic_line_radius_strip_singular_grid_transfer_pair import R


def pascal(width, j):
    return sum(1 << i for i in range(width) if i & j == j)


def insert(basis, vector):
    while vector:
        leading = vector.bit_length()
        if leading not in basis:
            basis[leading] = vector
            return True
        vector ^= basis[leading]
    return False


def ranks(width):
    rows = [pascal(width, j) for j in range(width)]
    stats = Counter()
    for step in (1 << h for h in range(width.bit_length())):
        for offset in range(step):
            keep = sum(1 << i for i in range(offset, width, step))
            outside, inside, lifted = {}, {}, {}
            for t, row in enumerate(rows, 1):
                insert(outside, row & ~keep)
                insert(inside, row & keep)
                if t % step == 0:
                    word = pascal(width//step, t//step-1)
                    mask = sum(1 << i for i in range(offset, width, step)
                               if word >> (i//step) & 1)
                    assert insert(lifted, mask)
                    span = dict(lifted)
                    for prev in rows[:t]:
                        insert(span, prev)
                    assert len(span) == t
                rank = t-len(outside)
                assert rank == t//step == len(lifted)
                stats["eliminations"] += 1
                stats["restriction errors"] += len(inside) != rank
    basis = {}
    for j, row in enumerate(rows):
        assert insert(basis, row)
        for odd in range(1, width, 2):
            for offset in (0, 1):
                mapped = sum(1 << i for i in range(width)
                             if row >> ((odd*i+offset) % width) & 1)
                assert not insert(basis, mapped)
                stats["substitutions"] += 1
    print("Width and rank controls", width, dict(stats))


def overlaps(width):
    jump = width//4
    mask = (1 << width)-1
    rows = residue_rows(2*width, width+width//2+jump+1)
    checks = failed = 0
    for k in range(width+2, width+width//2+2):
        t = k-1-width
        early = channels(rows[k], k)
        late = channels(rows[k+jump], k+jump)
        for a, b in zip(early, late):
            correction = (a & mask) ^ (b >> width)
            for j in range(t):
                assert not (pascal(width, j) & correction).bit_count() % 2
                checks += 1
            failed += (pascal(width, t) & correction).bit_count() % 2
    assert failed
    print("Width, verified full moments, failures one beyond", width, checks, failed)


def minimum(parent, rhs):
    # Each parent splits as x and x XOR p. Track three moments of x and x at zero.
    costs = {(0, 0): 0}
    for j in range(16):
        p = (parent >> j) & 1
        updated = {}
        for (bits, low), cost in costs.items():
            for x in (0, 1):
                add = (1 | (j & 3) << 1) if x else 0
                state = bits ^ add, x if j == 0 else low
                total = cost+x+(x ^ p)
                updated[state] = min(updated.get(state, 33), total)
        costs = updated
    return tuple(costs[rhs, x] for x in (0, 1))


def test_target():
    step = R//16
    seeds = {d: small_seeds(d, step) for d in BASES}
    totals = Counter()
    for q in heights():
        k = (61*q-1)//2
        t = k-1-R
        assert t//step == (t+10)//step == 3
        assert 2*t < R and (67*q-1)//2 > k
        odd = projected(q, 61, step, seeds[61]) ^ projected(q, 67, step, seeds[67])
        result = []
        for y in sorted(TAGS):
            word = sum(1 << j for j, x in odd if x == y)
            parent = (word ^ (word >> 16)) & 65535
            rhs = sum(((word & pascal(16, i)).bit_count() % 2) << i for i in range(3))
            low, high = minimum(parent, rhs)
            result.append((y, hex(parent), rhs, low, high))
            totals["parents"] += parent.bit_count()
            totals["eight"] += (parent & 0x5555).bit_count()
            totals["forced"] += min(low, high)
            totals["new check odd"] += rhs >> 2
            totals["preference at zero"] += low != high
            totals["previous lower"] += (word & 0x5555).bit_count() % 2
            totals["previous upper"] += (word & 0x55550000).bit_count() % 2
        print("q, tag/parent mask/syndrome/costs", q, result)
    assert totals["previous lower"] == totals["previous upper"] == 17
    assert totals["eight"] == 130
    print("Projection totals", dict(totals))


if __name__ == "__main__":
    for size in (4, 8, 16, 32, 64):
        ranks(size)
        if size >= 16:
            overlaps(size)
    test_target()
