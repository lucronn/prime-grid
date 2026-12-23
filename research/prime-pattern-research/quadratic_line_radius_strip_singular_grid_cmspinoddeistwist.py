"""Complete the two theta factors to an affine matching, then test actual lifts."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from theta_decode import Field, powers


def square(a, b):
    return a*a+b*b, b*b+2*a*b-a*a


def exponents(a, b, m):
    length, address = square(a, b)
    return (length-1)//4 % (m//2), (address+1)//8 % (m//4)


def inverse(key, m):
    """Lift the oriented pair, doubling the number of known bits minus one."""
    length, address = 4*key[0]+1, 8*key[1]-1
    a, b = 1, 2*((length-1)//4 % 2)
    modulus = 4
    while modulus < m:
        scale = min(modulus//2, m//modulus)
        left, right = square(a, b)
        u, v = (length-left)//(2*modulus), (address-right)//(2*modulus)
        inv = pow(a*(a+b)-b*(b-a), -1, scale)
        i = ((a+b)*u-b*v)*inv % scale
        j = (a*v-(b-a)*u)*inv % scale
        a, b = a+modulus*i, b+modulus*j
        modulus *= scale
    return (a+m//2) % m-m//2, (b+m//2) % m-m//2


def starts(t, modulus, bands, q):
    step, stride = 3*t//(4*bands), t//q
    for residue in range(0, 8, 2):
        heights = [y for y in range(t//4+residue, t//4+step, 8) if y % 3]
        for index in (0, -1):
            y = heights[index]
            choices = [x for x in range(1, stride, 4)
                       if (2*y*y-x*x+1) % (2*modulus) == modulus]
            yield y, choices[index]


def projected(counts, weights, n):
    tree = []
    leaves = [weights[tag] if counts[tag] % 2 else 0 for tag in range(n)]
    while len(leaves) > 1:
        tree.extend(leaves)
        size = len(leaves)//2
        leaves = [a ^ b for a, b in zip(leaves[:size], leaves[size:])]
    return tree + leaves


def replay(k, d, s, b):
    t, q, bands = 1 << k, 1 << s, 1 << b
    size = 2*q*bands
    m = 4*isqrt(t)
    step, stride = 3*t//(4*bands), t//q
    assert step % m == stride % m == 0
    series = factor(t//2-1)
    field = Field(8)
    weights = {a: powers(field, a, size) for a in (0, 1, 103)}
    primes = (3, 5, 7, 11, 13, 17, 19, 23)
    stats = Counter()
    box = {}
    for a in range(1-m//2, m//2, 4):
        for z in range(-m//2, m//2, 2):
            key = exponents(a, z, m)
            assert key not in box and inverse(key, m) == (a, z)
            box[key] = (a, z)
    assert len(box) == m*m//8
    stats["box"] = len(box)
    for base, start in starts(t, 1 << d, bands, q):
        stats["grids"] += 1
        first, second = base//2-1, (start-1)//4
        period = m//(2 if first % 2 else 4 if first % 4 else 8)

        def match(key):
            return (first-3*key[0]) % (m//2), (second+3*key[1]) % (m//4)

        def tag_for(key):
            c, z = box[key]
            small, rhs = square(c, z)
            if 3*small >= 2*t:
                return None
            a, w = inverse(match(key), m)
            large, lhs = square(a, w)
            y, x = (large+3*small)//2, (lhs-3*rhs)//2
            norm = 2*y*y-x*x
            if abs(x) >= y or not t*t//8 <= norm < t*t or not x % 3:
                return None
            j, h = divmod(y-base, step)
            i, r = divmod(x-start, stride)
            if h or r:
                stats["low only extras"] += 1
                return None
            assert 0 <= j < bands and -q <= i < q
            return j+bands*(i % (2*q)), norm

        seen, lifted, half = set(), Counter(), Counter()
        for seed in box:
            if seed in seen:
                continue
            key, orbit = seed, []
            while key not in seen:
                seen.add(key)
                orbit.append(key)
                key = match(key)
            assert key == seed and len(orbit) == period
            stats["cycles"] += 1
            active = 0
            for i in range(period//2):
                p, r = orbit[i], orbit[i+period//2]
                dx, dy = (abs(a-b) for a, b in zip(box[p], box[r]))
                assert dx in (0, m//2) and dy in (0, m//2) and dx+dy
                hits = tag_for(p), tag_for(r)
                assert not all(hits)
                if hits[0]:
                    half[hits[0]] += 1
                for hit in hits:
                    if hit:
                        active += 1
                        lifted[hit] += 1
            stats["active cycles"] += int(active > 0)
        expected = Counter()
        for j in range(bands):
            y = base+j*step
            row = coefficients(series, y)[0]
            for i in range(-q, q):
                x = start+stride*i
                norm = 2*y*y-x*x
                if abs(x) < y and t*t//8 <= norm < t*t and x % 3:
                    tag = j+bands*(i % (2*q))
                    expected[tag, norm] = row[(x-1)//4]
                    stats["positions"] += 1
        assert lifted == expected
        stats["terms"] += sum(lifted.values())
        for strike in (False, True):
            def selected(counts):
                return Counter({tag: count for (tag, norm), count in counts.items()
                                if not strike or all(norm % p for p in primes)})

            kept, test, missing = map(selected, (expected, lifted, half))
            for point, values in weights.items():
                ref = projected(kept, values, size)
                direct = []
                depth = size.bit_length()-1
                for level in range(depth, -1, -1):
                    cell = [0]*(1 << level)
                    for tag, count in test.items():
                        if count % 2:
                            cell[tag % len(cell)] ^= field.power(point, tag)
                    direct.extend(cell)
                assert direct == ref
                stats["field checks"] += len(ref)
                stats["half root misses"] += int(projected(missing, values, size)[-1] != ref[-1])
                if point == 103:
                    raw = 0
                    for tag, count in test.items():
                        signed = tag if tag < size//2 else tag-size
                        if count % 2:
                            raw ^= field.power(point, signed)
                    stats["signed root misses"] += int(raw != ref[-1])
    assert stats["half root misses"] and stats["low only extras"] and stats["signed root misses"]
    print(k, dict(stats))


if __name__ == "__main__":
    replay(10, 7, 3, 1)
    replay(12, 8, 3, 1)
