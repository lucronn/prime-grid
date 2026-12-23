"""Independent finite checks for a projected height join and contracted row phases."""

from collections import Counter, defaultdict
from math import comb, log, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeistwist import inverse
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsignedrow import chi
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsplithigh import actual_terms

FIELD = 65537


def phase_sum(n, x, y, stats):
    q = 1 << n
    unit = pow(3, (FIELD-1)//q, FIELD)
    root = [pow(unit, k, FIELD) for k in range(q)]
    assert root[q//2] == FIELD-1
    delta = x*x-2*y*y
    stride = 1 << ((n+1)//2)
    length = q//stride
    table = {}
    for a in range(q):
        scalar = []
        for h in range(1, q, 2):
            if (a-h*x) % 4:
                continue
            total = 0
            for b in range((-2*h*y) % 8, q, 8):
                c = b//2
                den = pow(a*a-2*c*c, -1, 4*q)
                d = a*x+2*c*y
                numerator = delta*d*den*h*h-2*delta*h+d
                assert numerator % 4 == 0
                total += root[(numerator//4) % q]
                stats["joint terms"] += 1
            scalar.append((h, -8*chi(x)*total*pow(q*q, -1, FIELD) % FIELD))

        def translated(t):
            return sum(value*root[(-h*x*t) % q] for h, value in scalar) % FIELD

        weight = 2*(1+root[(-a*q//4) % q])*pow(q, -1, FIELD)*(a % 2)
        for j in range(length):
            t = j*stride-q//8
            value = translated(t)
            table[a, j] = value
            assert value == weight*root[(-a*j*stride) % q] % FIELD
            stats["translations"] += 1
            stats["wrong phase"] += value != weight*root[(a*j*stride) % q] % FIELD
            early = translated(t+stride//2)
            stats["early shifts"] += early != weight*root[(-a*(j*stride+stride//2)) % q] % FIELD
        assert sum(table[a, j] for j in range(length)) % FIELD == 0
        stats["full period"] += 1
    slots = list(range(-2, 2))
    for step in (1, 2, 4):
        for residue in range(step):
            node = [j for j in slots if j % step == residue]
            transformed = [sum(table[a, j % length] for j in node) % FIELD for a in range(q)]
            assert all(bool(t) == bool(a % 2) for a, t in enumerate(transformed))
            for v in range(q):
                count = sum(t*root[a*v % q] for a, t in enumerate(transformed)) % FIELD
                target = sum(sign for j in node for k, sign in enumerate((1, 1, -1, -1))
                             if (v-stride*j-k*(q//4)) % q == 0)
                assert count == target % FIELD
                stats["cyclic cells"] += 1


def lift_keys(stats):
    for depth in range(2, 9):
        m = 1 << depth
        for h in range(m//2):
            for z in range(m//4):
                a = b = h % 2
                for bit in range(1, depth-1):
                    r = 2*(h+z)-a-a*a-2*b*b
                    s = h+2*z-b-2*a*b
                    assert (r | s) % (1 << bit) == 0
                    a += r & (1 << bit)
                    b += s & (1 << bit)
                expected = inverse((h, z), m)
                def center(t):
                    return (t+m//2) % m-m//2
                pair = (center(1+2*(a-b)), center(2*b))
                assert pair == expected
                stats["keys"] += 1
                stats["conjugated keys"] += (center(1+2*(a+b)), center(-2*b)) != expected


def divisor_test():
    stats = Counter()
    for n in range(1, 8192, 2):
        remaining = n
        powers = Counter()
        p = 3
        while p*p <= remaining:
            while remaining % p == 0:
                powers[p] += 1
                remaining //= p
            p += 2
        if remaining != 1:
            powers[remaining] += 1
        copies = [(p, j) for p, e in powers.items() for j in range(1, e+1)]

        def gain(copy):
            p, j = copy
            return log((j+7)/j)/log(p)

        selected = Counter()
        small = 1
        for p, j in sorted(copies, key=gain, reverse=True):
            if (small*p)**125 > n**83:
                break
            assert j == selected[p]+1
            small *= p
            selected[p] += 1
        d8 = prod(comb(e+7, 7) for e in powers.values())
        d23 = prod(comb(e+22, 22) for e in selected.values())
        assert n % small == 0 and small**125 <= n**83 and d8 <= 23*d23
        stats["divisor cases"] += 1
    assert 8**125 < 23**83
    print("Divisors", dict(stats))


def hashes():
    stats = Counter()
    for n in range(2, 9):
        size = 1 << n
        for b in range(1, n+1):
            width = 1 << (n-b)
            for gap in range(1, size):
                distances = [(gap*u) % size for u in range(1, size, 2)]
                near = sum(min(t, size-t) < width for t in distances)
                assert near*(1 << b) <= size
                if gap % width == 0:
                    assert near == 0
                stats["gaps"] += 1
                stats["low truncation aliases"] += gap % (1 << b) == 0

    common, stride, lifts, y = 8, 32, 4, 118
    group = actual_terms(factor(y//2-1), y, common, stride)
    base = next(x for x in group if (2*y*y-x*x+1) % (2*common) == common)
    terms = group[base]
    assert terms
    bits = 6
    size = 1 << bits
    assert all(r < size for r, _, _ in terms)
    by_height = defaultdict(list)
    for r, lift, slot in terms:
        by_height[r].append((lift, slot))
    for b in range(1, bits+1):
        total = 0
        unequal = sum(r != t for r, _, _ in terms for t, _, _ in terms)
        for u in range(1, size, 2):
            def label(r):
                return (r*u % size) >> (bits-b)
            for lift in range(lifts):
                left = [(r, i) for r, v, i in terms if v % 2 == lift % 2]
                right = [t for t, v, _ in terms if v//2 == lift//2]
                baseline = Counter(i for r, i in left for t in right if r == t)
                true = Counter(i for _, v, i in terms if v == lift)
                crosses = Counter()
                for points in by_height.values():
                    for j, (v, i) in enumerate(points):
                        for k, (w, _) in enumerate(points):
                            if j != k and (v % 2+2*(w//2)) == lift:
                                crosses[i] += 1
                assert baseline == true+crosses
                cyclic = Counter((label(r), i) for r, i in left)
                factors = Counter((-label(t)) % (1 << b) for t in right)
                result = Counter()
                for (key, i), count in cyclic.items():
                    result[i] += count*factors[-key % (1 << b)]
                missed = sum(result.values())-sum(baseline.values())
                assert all(result[i] >= count for i, count in baseline.items())
                if b == bits:
                    assert missed == 0
                total += missed
                stats["hashed joins"] += 1
                stats["extra pairs"] += missed
        assert total*(1 << b) <= size*unequal
        stats["bounds"] += 1
    print("Height labels", dict(stats))


if __name__ == "__main__":
    counts = Counter()
    for level in (6, 7, 8):
        for center in ((1, 2), (5, 4)):
            phase_sum(level, *center, counts)
    lift_keys(counts)
    print("Joint phase and inverse", dict(counts))
    divisor_test()
    hashes()
