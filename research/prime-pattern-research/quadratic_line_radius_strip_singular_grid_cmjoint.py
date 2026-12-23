"""Joint Cartier recurrence and dyadic cancellation on the two terminal children."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmcartier import tower_branches
from quadratic_line_radius_strip_singular_grid_cmdyadic import delta, even, multiply, square
from quadratic_line_radius_strip_singular_grid_cmsection import mark, product


def joint(s, r, stats):
    q = 1 << s
    target = q*4**r
    limit = q*target
    quotient = product(delta(limit) ^ delta(limit, 5), 2*limit, limit)
    packed = quotient.to_bytes((limit+8)//8, "little")
    x = delta(target)
    mask = (1 << (target+1))-1
    branch = tower_branches(target)
    for b in range(1-2*q, 2*q, 4):
        shift = (b*b-1)//8
        g = sum((packed[i//8] >> (i % 8) & 1) << ((i+shift)//q)
                for i in range((-shift) % q, limit-shift+1, q))
        children = [0, 0]
        truth = [0, 0]
        for z in range(-(1 << r), (1 << r)+1):
            e = 2*q*z*z+b*z
            if e > target:
                continue
            children[z % 2] ^= 1 << e
            label = 8*limit-(b+4*q*z)**2
            if label > 0 and label % 5 in (2, 3):
                truth[z % 2] ^= mark(label)
        series = children[0] ^ children[1]
        common = multiply(series, g, mask)
        direct = [multiply(word, g, mask) for word in children]
        assert [word >> target for word in direct] == truth
        # The generator's Artin-Schreier image is the other parent's Tate coordinate.
        f, _, v, _ = branch(s+2, b+2*q)
        assert f == multiply(x, square(v, mask), mask)
        alpha = 1
        while f:
            alpha ^= f
            f = square(f, mask)
        assert multiply(alpha, series, mask) == children[0]
        correction = 0
        bound = target
        for j in range(1, s+2*r+1):
            odd_part = even(multiply(x, common, (1 << (bound+1))-1))
            bound //= 2
            short = (1 << (bound+1))-1
            correction = even(correction) ^ multiply(v & short, odd_part, short)
            common = even(common)
            direct = [even(word) for word in direct]
            projected = correction ^ multiply(alpha & short, common, short)
            assert [projected, projected ^ common] == direct
            stats["projected bits"] += 2*(bound+1)
            if j == 2*r-1 and abs(b) < q:
                stats["early checks"] += 1
                stats["early errors"] += (correction >> bound) != truth[1]
            if j == 2*r and abs(b) < q:
                assert correction >> bound == truth[1]
        assert correction >> 1 == truth[1]
        stats["children"] += 2
        stats["odd"] += sum(truth)
    branch.cache_clear()


def progression(start, step, limit):
    if start >= limit:
        return 0
    count = 1+(limit-1-start)//step
    return (((1 << (count*step))-1)//((1 << step)-1)) << start


def odd_expansion(limit, scale):
    """For each signed m, bit A records the pair (A,m) over the binary field."""
    rows = [0]*(2*limit-1)
    mask = (1 << limit)-1
    raw = 0
    for step in range(scale, limit, 2*scale):
        powers = progression(step, 2*step, limit)
        radius = isqrt(limit-1-step)
        for z in range(-radius, radius+1):
            value = (powers << (z*z)) & mask
            rows[limit-1+z+step] ^= value
            rows[limit-1+z-step] ^= value
            raw += 2*value.bit_count()
    return rows, raw


def collapsed(rows, limit):
    """Test intentionally narrow spacing 2q=4 and b=1 at exponents below 2*limit."""
    out = [0]*4
    mask = (1 << (limit//2))-1
    visible = 0
    for m, word in enumerate(rows, 1-limit):
        carry, residue = divmod(m, 4)
        adjusted = (word << carry if carry >= 0 else word >> (-carry)) & mask
        visible += adjusted.bit_count()
        out[residue] ^= adjusted
    return visible-sum(word.bit_count() for word in out)


def slices(r):
    limit = 1 << (2*r)
    bmax = limit//2
    first, _ = odd_expansion(limit, 1)
    stats = Counter()
    stats["first weight"] = sum(w.bit_count() for w in first)
    stats["narrow collision loss"] = collapsed(first, limit)
    for i in range(1, 2*r):
        scale = 1 << i
        direct, raw = odd_expansion(limit, scale)
        stencil = progression(0, 2*scale, limit)
        mask = (1 << limit)-1
        weight = 0
        for m, word in enumerate(direct, 1-limit):
            pos = limit-1+m
            residue = (m*m+scale) % (2*scale)
            assert word == first[pos] & (stencil << residue) & mask
            first[pos] ^= word
            weight += word.bit_count()
        stats["later weight"] += weight
        stats["narrow collision loss"] += collapsed(direct, limit)
        if i >= r+1:
            assert weight == raw
            stats["injective weight"] += raw
        if i == 2*r-1:
            for sign in (-1, 1):
                # q=8B, b=1 or -3. Only A=B with bm<0 reaches below N here.
                b = 1 if sign == 1 else -3
                survivors = []
                for m, word in enumerate(direct, 1-limit):
                    assert abs(b*m) < 16*bmax
                    assert not word & ((1 << bmax)-1)
                    if word >> bmax & 1 and m*b < 0:
                        survivors.append(m)
                assert survivors == [-sign*bmax]
                stats["boundary checks"] += 1
    for m, word in enumerate(first, 1-limit):
        expected = 1 << (m*m) if m % 2 and m*m < limit else 0
        assert word == expected
    stats["diagonal"] = sum(w.bit_count() for w in first)
    assert stats["first weight"] == stats["later weight"]+stats["diagonal"]
    assert stats["narrow collision loss"] > 0
    print("Sparse r", r, dict(stats))


def divisor_count(x):
    y = isqrt(x)
    return 2*sum(x//d for d in range(1, y+1))-y*y


def costs():
    for lag in (20, 21, 22):
        r = lag+4
        cutoff = 1 << (r-3)
        pairs = divisor_count(cutoff)-divisor_count(cutoff//2)
        lower = 2*((1 << r)-1)*pairs
        radius = isqrt(1 << (2*r-1))
        leaves = 2*(radius//2)+1
        print("Lag, odd pairs, off-diagonal lower, even slots, ratio",
              lag, pairs, lower, leaves, lower/leaves)


def rectangle_checks():
    for r in (4, 5, 6):
        limit = 1 << (2*r-1)
        q, b = 8*limit, 5
        radius = 1 << (r-2)
        first, _ = odd_expansion(limit, 1)
        seen = set()
        active = Counter()
        for n in range(limit//2, 3*limit//4, 2):
            i = (n & -n).bit_length()-1
            for sign in (-1, 1):
                for z in range(1-radius, radius):
                    a, m = z*z+n, z+sign*n
                    assert abs(m) > limit//3+isqrt(limit)
                    assert first[limit-1+m] >> a & 1
                    assert (a-m*m) % (2 << i) == 1 << i
                    e = 2*q*a+b*m
                    assert 0 < e < 2*q*limit and e not in seen
                    seen.add(e)
                    label = 8*q*(2*q*limit-e)-b*b
                    active[i] += label % 5 in (2, 3)
        assert len(seen) == (limit//4)*(2*radius-1)
        for j in range(1, 2*r-2):
            visible = sum(count for i, count in active.items() if i >= j)
            assert visible >= 4*(2*radius-1)*(limit//(20 << j))
        print("Distinct positions, admitted", r, len(seen), sum(active.values()))
    for lag in (20, 21, 22):
        r = lag+4
        limit = 1 << (2*r-1)
        count = (1 << (r-1))-1
        lower = [4*count*(limit//(20 << j)) for j in range(1, 2*r-2)]
        print("Lag, first lower, admitted lower, prefixes above 2^61", lag,
              count*(limit//4), lower[0], sum(x > 1 << 61 for x in lower))


def endpoint_checks():
    stats = Counter()
    example = None
    bound = 128
    for s in range(6, 11):
        q = 1 << s
        for b in range(25, q, 40):
            for z in (0, 5, -5):
                label = 8*q*bound*b-(b+4*q*z)**2
                if label <= 0:
                    continue
                unit = label
                while unit % 5 == 0:
                    unit //= 5
                count = sum(unit % d == 0 for d in range(1, isqrt(unit)+1, 2))
                bit = int(unit % 5 in (2, 3)) & count
                solutions = 0
                for v in range(1, isqrt((2*label-1)//5)+1, 2):
                    x = 2*label-5*v*v
                    solutions += isqrt(x)**2 == x
                assert bit == solutions % 2
                stats["all"] += 1
                if isqrt(b)**2 == b:
                    continue
                if z == 0:
                    assert bit == 0
                    stats["central nonsquare"] += 1
                else:
                    stats["outer nonsquare"] += 1
                    stats["outer nonzero"] += bit
                    if bit and example is None:
                        example = q, b, z, label, unit
    assert example
    print("Endpoint checks, example q,b,z,label,unit", dict(stats), example)


if __name__ == "__main__":
    for window in ((1, 2, 3), (4, 5)):
        totals = Counter()
        for s in window:
            for r in (2, 3):
                joint(s, r, totals)
        print("Small depths", window, dict(totals))
    for r in range(2, 7):
        slices(r)
    costs()
    rectangle_checks()
    endpoint_checks()
