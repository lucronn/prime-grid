"""Sign-resolved row parity, tuple retention and a finite upper sieve."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import multiplicities
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import SCALE, base_survival, up
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections import box, components, local
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel import R
from structure import primes_through


def price():
    split, inert = base_survival()
    density = F(split*inert, SCALE**2)
    assert density > F(18264446, 10**8)
    q = 1 << 16
    raw = wheel = 1
    axes = SCALE
    for p in primes_through(65536):
        if p < 5 or (p > 1024 and p % 8 not in (1, 7)):
            continue
        wheel *= p
        for size in components(p):
            total, most = local(size, p, 1)
            raw *= total
            # At least one of the two roots is nonzero.
            exceptional = 4*most-total
            axes = up(axes*(total+exceptional), total)

    assert wheel.bit_length() == 47693 and raw.bit_length() == 95386
    pi_low, pi_up = F(314159265358, 10**11), F(314159265359, 10**11)
    log_unit, log_two = F(88137358, 10**8), F(69314718, 10**8)
    radius = 26_000_000
    loss = F(1, 1 << 20)
    hit = q*(1+R)*raw/(9*wheel**2)
    harmonic = (1-loss)*pi_low**2*log_unit/18*(radius-256)*log_two
    sieve = harmonic*F(2, 3)*density*raw/wheel**2
    cap = 386*hit*pi_up**2/sieve
    assert cap < F(30631, 1000)
    print("Mean hits, 386 rows, denominator", float(hit*pi_low**2),
          float(386*hit*pi_up**2), float(sieve))
    print("Prime multiplier, one in 64, necessary fraction", float(cap),
          float(cap/64), float(1/(2*cap)))
    print("Axis moment upper and 32-axis prime debit", float(F(axes, SCALE)),
          float(cap*F(axes, SCALE << 32)))
    h, block = 14_000_001, 14_150_000
    low = 55_745_324
    fourier = 8+26+104+max(3*h-3*block, low-4*block)
    diameter = 5+low+47693+block+radius//2-83245323
    boundary = diameter+200000+16+14
    print("Fourier, diameter, boundary exponents", fourier, diameter, boundary)
    assert fourier < -449800 and boundary < -102200
    assert 1+2*radius*F(694, 1000) < 1 << 26
    assert boundary+312+60 < -100000


def selberg():
    # Equal norms on different prime ideals are separate sieve variables.
    norms = (7, 7, 7, 7, 25, 25)
    n = len(norms)
    masks = range(1 << n)
    def values(items):
        return [prod(items[i] for i in range(n) if m >> i & 1) for m in masks]

    size = values(norms)
    totient = values([p-1 for p in norms])
    complete = values([F(1, p) for p in norms])
    tests = strict = 0
    for z in (7, 25, 49, 175, 344):
        allowed = [m for m in masks if size[m] <= z]
        weight = [F(1, v) for v in totient]
        denominator = sum(weight[m] for m in allowed)
        lam = {}
        for m in allowed:
            inner = sum(weight[j] for j in allowed if j & m == 0 and size[j]*size[m] <= z)
            lam[m] = (-1)**m.bit_count()*F(size[m], totient[m])*inner/denominator
        assert lam[0] == 1 and max(map(abs, lam.values())) == 1
        moment = sum(a*b*complete[i | j] for i, a in lam.items() for j, b in lam.items())
        assert moment == 1/denominator
        for hit in masks:
            square = sum(a for i, a in lam.items() if hit & i == i)**2
            live = all(size[1 << j] > z or not (hit >> j & 1) for j in range(n))
            assert square >= int(live)
            tests += 1
            strict += square > int(live)
    print("Sieve comparisons and strict", tests, strict)


def binary():
    for h in range(2, 6):
        m = 1 << h
        roots = Counter()
        for a in range(1, m, 4):
            for b in range(0, m, 2):
                roots[box(a, b)] += 1
        targets = Counter()
        for (l, w), (j, t) in product(roots, repeat=2):
            targets[(w-3*t)//2 % m, (l+3*j)//2 % m] += roots[l, w]*roots[j, t]
        assert len(targets) == 2**(2*h-3)
        assert set(targets.values()) == {2**(2*h-3)}
        assert all(x % 4 == 1 and y % 2 == 0 for x, y in targets)
        print("Precision, targets, multiplicity", h, len(targets), next(iter(targets.values())))


def term_list(size):
    terms = defaultdict(list)
    bound = isqrt(2*size)
    for a in range(-bound, bound+1):
        if a % 4 != 1:
            continue
        for b in range(-bound, bound+1):
            if b % 2:
                continue
            l, w = box(a, b)
            if l < 2*size:
                terms[l].append((w, a, b))
    return terms


def local_roots(wheel, a, b, c, d):
    if wheel == 5:
        # One inert field, represented in the basis 1, sqrt(2).
        return ((a+b, b), (c-d, c))
    assert wheel == 7
    return tuple((z,) for t in (3, 4) for z in (a+b+t*b, c-d+t*c))


def signs(wheel, roots):
    canonical = []
    code = 0
    for i, root in enumerate(roots):
        pos = tuple(x % wheel for x in root)
        neg = tuple(-x % wheel for x in root)
        canonical.append(min(pos, neg))
        code |= int(pos > neg) << i
    return tuple(canonical), code


def tree(wheel, k, d, s):
    size, q = wheel << k, 1 << s
    stride = size//q
    terms = term_list(size)
    primes = set(primes_through(2*size**2))
    stats = Counter()
    for y in range(2*up(175*size, 2048), size, 2):
        if y % 3 == 0:
            continue
        row = defaultdict(list)
        for j, right in terms.items():
            for (w, a, b), (z, c, f) in product(terms.get(2*y-3*j, ()), right):
                x = (w-3*z)//2
                n = 2*y*y-x*x
                if (n+1) % (2 << d) != 1 << d or n % wheel == 0:
                    continue
                assert n > 0 and x % 3
                roots = local_roots(wheel, a, b, c, f)
                section, code = signs(wheel, roots)
                row[x].append((section, code, (a % 4, b % 4, c % 4, f % 4)))
        for base in range(1, stride, 4):
            n0 = 2*y*y-base*base
            if (n0+1) % (2 << d) != 1 << d or gcd(n0, wheel) > 1:
                continue
            stats["starts"] += 1
            groups = defaultdict(Counter)
            marked = []
            for i in range(-2*q, 2*q):
                x = base+stride*i
                n = 2*y*y-x*x
                records = row.get(x, ())
                expected = n > 0 and x % 3 and multiplicities(x, y, n)[0]
                assert len(records) % 2 == int(expected)
                if expected:
                    marked.append(i)
                if x % 3 and n in primes:
                    assert len(records) == 1
                    stats["primes"] += 1
                    stats["lost primes"] += records[0][1] != 0
                for section, code, low in records:
                    groups[i % (4*q), section, low][code] += 1
            for level in range(s+2, -1, -1):
                period = 1 << level
                result = Counter()
                one = Counter()
                parent = defaultdict(Counter)
                for (index, section, low), hist in groups.items():
                    result[index] += sum(hist.values())
                    one[index] += hist[0]
                    for code, count in hist.items():
                        for bit, component in enumerate(section):
                            if any(component):
                                stats["flips"] += 1
                                stats["changed flips"] += count % 2 != hist[code ^ (1 << bit)] % 2
                    if level:
                        parent[index % (period//2), section, low].update(hist)
                counts = Counter(i % period for i in marked)
                for index in range(period):
                    assert result[index] % 2 == counts[index] % 2
                    stats["nodes"] += 1
                    stats["changed nodes"] += result[index] % 2 != one[index] % 2
                groups = parent
    print("Shape", (wheel, k, d, s), dict(stats))
    assert stats["changed flips"] and stats["lost primes"]
    return stats


if __name__ == "__main__":
    price()
    selberg()
    binary()
    total = Counter()
    for args in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        total.update(tree(*args))
    print("Combined", dict(total))
