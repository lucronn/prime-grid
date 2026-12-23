"""Two inert bands, deep reflected cells, and ordinary coefficients at the next cut."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import comb, gcd, isqrt, prod

from prime_cache_edges import actual_points
from prime_cache_rank import binary_rank
from prime_cube_compact import LOG_HI, LOG_LO
from prime_row_origin import H, crt, guard_check
from prime_row_shared import LENGTH, SCALE
from prime_scalar_lift import cells, normalized
from theta_decode import Field


def prices(reverse=False):
    base = LENGTH+1
    mass = F(7894099124832308, SCALE)
    eta = F(64580536727503621, SCALE)
    survival = eta**2*(1-mass*F(base+1, base*base))-F(1, 2**300)
    assert survival > F(".8032")
    assert 4*(1-survival)**64 < F(1, 2**145)
    single_counts = sum(comb(2*LENGTH, j) for j in range(6))
    pair_counts = sum(comb(2*LENGTH, j) for j in range(5))
    assert single_counts*2**29 < 2**(400-260)
    assert 2*pair_counts*2**29 < 2**(365-250)
    mu_lo = F(LENGTH*2084512095583978506, SCALE*H)/LOG_HI
    mu_hi = F(LENGTH*2084512095586322913, SCALE*H)/LOG_LO
    inflation = (2*mass)**5/(120*survival)
    collision = (int(not reverse)+mass)/((base-1)*survival)
    assert collision < F(".00000067")
    lower = mu_lo*(1-(2*mass)**6/(720*survival)-F(1, 2**180))
    upper = mu_hi*(F(H, H-27)*(1+inflation)+F(1, 2**180))
    second = mu_hi**2*(F(H, H-27)**2*(1+inflation+collision)+F(1, 2**180))
    extra = (mu_hi*F(H, H-283)/base+F(LENGTH, 2**127))/survival
    assert lower*survival*2**25 > LENGTH
    print("survival, mean, second, extra, collision", *map(float, (
        survival, lower, upper, second, extra, collision)))
    for capacity, reads in ((1, 4), (2, 3)):
        for n in (reads-1, reads):
            chance = (lower-second/capacity)*sum((1-upper)**i for i in range(n))
            net = chance-n*extra-F(".002002")-F(1, 2**60)
            assert (net > F(".5")) == (n == reads)
            print("capacity, reads, conditional lower", capacity, n, float(net))


def local():
    stats = Counter()
    length = 3
    for p in (5, 11, 17, 23):
        for i in range(length):
            g = length+i
            if g >= p:
                continue
            for j in range(length):
                collisions = 0
                for x in range(p):
                    ordinary, other = [], []
                    for delta in range(p):
                        s = length+p*delta
                        anchor = -length*g+p*(x-j*delta)
                        first = (anchor+g*s) % (p*p) == 0
                        second = (anchor+(s+i)*s) % (p*p) == 0
                        assert first == ((x+(g-j)*delta) % p == 0)
                        assert second == ((x+(g+length-j)*delta) % p == 0)
                        stats["local checks"] += 1
                        if first:
                            ordinary.append(delta)
                        if second:
                            other.append(delta)
                    assert len(ordinary) == 1
                    if (g+length-j) % p == 0:
                        assert len(other) == (p if x == 0 else 0)
                        stats["zero slope classes"] += 1
                    else:
                        assert len(other) == 1
                        collisions += ordinary == other
                if (g+length-j) % p:
                    assert collisions == 1
                    stats["single collision"] += 1
    print("guard algebra", dict(stats))


def reversed_local():
    stats = Counter()
    for i, p in enumerate((11, 17, 23)):
        g, offset = 3+i, 2*i+1
        assert g+offset < p
        for j in range(3):
            collisions = 0
            for x in range(p):
                roots = []
                for delta in range(p):
                    s = offset+p*delta
                    anchor = -g*offset+p*(x-j*delta)
                    first = anchor+g*s
                    second = anchor+(s+2-i)*s
                    assert second == first+s*(s-offset)
                    assert (first//p) % p == (x+(g-j)*delta) % p
                    assert (second//p) % p == (x+(g+offset-j)*delta) % p
                    if second % (p*p) == 0:
                        roots.append(delta)
                        collisions += first % (p*p) == 0
                    stats["reverse checks"] += 1
                assert len(roots) == 1
            assert collisions == 1
            stats["collision classes"] += 1
    print("reverse guard", dict(stats))


def old_band():
    guards = {11: 3, 17: 4, 23: 5}
    wheel = 96*prod(guards)
    start = crt({96: 31, **guards})
    first = crt({96: 0, **dict.fromkeys(guards, -1)})
    stats = Counter()
    for j in range(1, 12):
        s = first+wheel*j
        for anchor in range(start, s, wheel):
            if not guard_check(anchor, s, guards):
                continue
            stats["old accepted"] += 1
            hits = 0
            for i in range(3):
                label = anchor+(s+i)*s
                hits += sum(label % n == 0 for n in range(1, isqrt(label)+1, 2)) % 2
            stats["nonempty second band"] += hits > 0
            if stats["old accepted"] == 8:
                assert stats["nonempty second band"]
                print("old guards", dict(stats))
                return
    raise AssertionError("insufficient old guard rows")


def check_both(anchor, step, guards):
    wheel = prod(guards)
    address = crt({p*p: g for p, g in guards.items()})
    first = (anchor+step*address) % (wheel*wheel)
    other = (first+step*(step-3)) % (wheel*wheel)
    assert first % wheel == other % wheel == 0
    ok = gcd((first//wheel)*(other//wheel), wheel) == 1
    old = guard_check(anchor, step, guards)
    high = all((anchor+(step+g-3)*step) % (p*p) for p, g in guards.items())
    assert ok == (old and high)
    return old, high


def linear_count(n, v, total):
    if total < 0:
        return 0
    g = gcd(n, v)
    if total % g:
        return 0
    step = v//g
    start = (total//g)*pow(n//g, -1, step) % step
    return max(0, 1+(total//n-start)//step)


def norm_word(anchor, step):
    result = 0
    for i, _, _ in actual_points([anchor+i*step for i in range(3)]):
        result ^= 1 << i
    return result


def band(anchor, s):
    low = norm_word(anchor, s)
    high = norm_word(anchor+s*s, s)
    rays = aligned = 0
    for n, v, c in cells(s, anchor):
        for i in range(3):
            total = s+i-c
            if total < 0:
                continue
            ray = (total % n == 0) ^ (total % v == 0) ^ (total == 0)
            gap = min(n+v, 2*s-n-v)
            count = linear_count(n, v, total)+linear_count(n, v, total-gap)
            rays ^= int(ray) << i
            aligned ^= (count % 2) << i
    assert rays == high and aligned == high ^ low ^ 6
    return low, high, aligned


def guard_rows():
    stats = Counter()
    candidates = {}
    for modulus in (96, 24):
        for primes in permutations((5, 11, 17, 23), 3):
            guards = dict(zip(primes, (3, 4, 5)))
            if primes[-1] == 5:
                continue
            wheel = prod(primes)
            step = crt({modulus: 0, wheel: 3})
            first = crt({modulus: 31, **{p: -3*g for p, g in guards.items()}})
            for s in range(step, 960001, modulus*wheel):
                for anchor in range(first, s, modulus*wheel):
                    if anchor < 9 or gcd(anchor, 6) > 1:
                        continue
                    old, high = check_both(anchor, s, guards)
                    stats[modulus, "CRT"] += 1
                    stats[modulus, "both"] += old and high
                    stats[modulus, "old only"] += old and not high
                    if old:
                        candidates[anchor, s] = high
    for (anchor, s), high in sorted(candidates.items(), key=lambda row: row[0][1]):
        if stats["sample", high] >= 8:
            continue
        low, actual, aligned = band(anchor, s)
        if high:
            assert not actual and aligned ^ low == 6
        stats["sample", high] += 1
        stats["old-only band errors"] += not high and actual != 0
        stats["low nonempty"] += low != 0
        if stats["sample", True] == stats["sample", False] == 8:
            break
    assert stats["sample", True] == stats["sample", False] == 8
    print("bands", dict(stats))


def deep_progression(d, w):
    # Preserve exact v2 and all public-order residues using bounded surrogates.
    s = 2**w*LENGTH*3*5*1000003
    modulus = 2**(d+1)*LENGTH*3*5
    residue = crt({2**(d+1): 2**d-1, LENGTH: 1+(w % 7)*(LENGTH//7), 3: 1, 5: 2})
    anchor = (s//64)//modulus*modulus+residue
    assert 60*anchor < s < 65*anchor and (anchor+1) & -(anchor+1) == 2**d
    if w > 2*d:
        h = 2**d
        r, e = 1, 0
        start = h*(s-anchor)//(2*s)+1
        spacing = 1
    else:
        h = 2**((w+1)//2+5)
        r = h*h//(2**w)
        odd = s >> w
        linear = (anchor+1)*r//h
        e = min(range(odd % 8, r+1, 8), key=lambda j: abs(r*anchor-s*j))
        root = 1
        precision = 8
        while precision < r:
            if (odd*root*root+linear*root-e) % (2*precision):
                root += precision//2
            precision *= 2
        assert (odd*root*root+linear*root-e) % r == 0
        edge = h*((s-anchor)*r+e*s)//(2*s*r)
        spacing = r//2
        start = edge+1+(root-edge-1) % spacing
    return s, anchor, h, r, e, start, spacing


def deep_panel(d, w):
    s, anchor, h, r, e, start, spacing = deep_progression(d, w)
    field = Field(21)
    generator = field.generator()
    rows = [[], [], []]
    depth = s
    for j in range(start, start+84*spacing, spacing):
        n, v = 1+j*(s//h), anchor+j*(s//h)-e*(s//r)
        c, rem = divmod(n*v-anchor, s)
        assert rem == 0 and 0 < n < s and 0 < v < s and n+v > s
        assert n % 4 == 1 and n % LENGTH == 1 and v % LENGTH == anchor % LENGTH
        depth = min(depth, c+s-n-v)
        # Use the smaller-sum member for the normalized formulas.
        packed = [0, 0, 0]
        for index, exponent in enumerate((1, 3)):
            point = field.power(generator, exponent)
            values = normalized(field, point, s-v, s-n, c+s-n-v)
            for kind, value in enumerate(values):
                slope = c % 2
                if kind == 2:
                    for z in (n, v):
                        power = field.power(point, z)
                        slope ^= field.mul(power, field.inverse(1 ^ power))
                derivative = field.mul(slope, value)
                packed[kind] |= (value | (derivative << 42)) << (21*index)
        for basis, vector in zip(rows, packed):
            basis.append(vector)
    ranks = [binary_rank(basis) for basis in rows]
    assert ranks == [84]*3 and 10000*depth > 2499*s and 4*depth < s
    print("deep rank, w, start fraction", ranks, w, depth/s)


if __name__ == "__main__":
    prices()
    prices(reverse=True)
    local()
    reversed_local()
    old_band()
    guard_rows()
    for valuation in (65, 66, 127, 128, 129):
        deep_panel(64, valuation)
