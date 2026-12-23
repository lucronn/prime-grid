"""Odd dyadic selectors and direct evaluation on the unreduced primitive roots."""
from collections import Counter, defaultdict
from functools import cache
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinclass import all_classes
from quadratic_line_radius_strip_singular_grid_cmspinjoin import raw_labels
from quadratic_line_radius_strip_singular_grid_cmspintheta import reduced

NORMS = (1, 2, 3, 4, 5, 8, 9)
SQUARES = (1, 9, 25)


def valuation_parity(a):
    return ((a & -a).bit_length()-1) % 2


def neighbors(form):
    """Index-two sublattices in the two isotropic directions."""
    a, b, d = form
    edges = {}
    if a % 2 == 0:
        edges[b % 4] = reduced(a//2, b, 2*d)[0]
    if d % 2 == 0:
        edges[-b % 4] = reduced(2*a, b, d//2)[0]
    if (a+b+d) % 2 == 0:
        edges[(b+2*d) % 4] = reduced(2*a, 2*a+b, (a+b+d)//2)[0]
    return edges[1], edges[3]


def leading_pair(form):
    a, b, d = form
    return sorted(min(4*a, x)//2 for x in (a, d, a+d-abs(b)) if x % 2 == 0)


def by_minimum(form, forward):
    return 1 ^ valuation_parity(form[0]) ^ valuation_parity(forward[0])


@cache
def directions(form, value, primitive=True):
    """Count direction vectors up to sign by testing the completed square."""
    a, b, d = form
    delta = 4*a*d-b*b
    total = 0
    for y in range(isqrt(4*a*value//delta)+1):
        rest = 4*a*value-delta*y*y
        t = isqrt(rest)
        if t*t != rest:
            continue
        for z in {t, -t}:
            x, rem = divmod(z-b*y, 2*a)
            if not rem and (y or x > 0) and (not primitive or gcd(x, y) == 1):
                total += 1
    return total


def conic_directions(delta, c, g, b, m):
    """For odd square m, count all vectors of norm 2m without reduction."""
    r = (delta-20*c*c)//(g*g)
    total = 0
    for j in range(g, isqrt(8*m-1)+1, 2*g):
        square = (8*m-j*j)*delta-160*m*c*c
        if square < 0:
            continue
        t = isqrt(square)
        if t*t == square:
            total += sum((x-b*j) % (2*r*g) == 0 for x in {t, -t})
    return total


def direct_direction_bit(delta, c, m, stats):
    """Eliminate y entirely, retaining a fixed square list and two local tests."""
    h = delta-20*c*c
    result = missing_size = missing_support = 0
    for j in range(1, isqrt(8*m-1)+1, 2):
        factor = 8*m-j*j
        rest = factor*delta-160*m*c*c
        if rest <= 0 or isqrt(rest)**2 != rest:
            continue
        for g in range(1, j+1, 2):
            if j % g or h % (g*g) or gcd(g, c) > 1:
                continue
            r = h//(g*g)
            common = gcd(r, c*(j//g))
            size = factor % common == 0
            outside = r//common
            left = common
            while (part := gcd(left, outside)) > 1:
                left //= part
            support = left == 1
            result ^= size and support
            missing_size ^= support
            missing_support ^= size
    stats["cross parities"] += 1
    stats["without size"] += result != missing_size
    stats["without support"] += result != missing_support
    return result


def root_table(limit):
    roots = defaultdict(set)
    for v in range(1, isqrt(2*limit//5)+1, 2):
        for u in range(1, isqrt(2*limit-5*v*v)+1, 2):
            r = (u*u+5*v*v)//2
            if gcd(u, v) == 1 and r % 5:
                y = u*pow(v, -1, r) % r
                roots[r].add(min(y, r-y))
    return roots


def root_pairs(delta, roots):
    for c in range(isqrt(delta//20)+1):
        h = delta-20*c*c
        for g in range(1, isqrt(h)+1, 2):
            r, rem = divmod(h, g*g)
            if rem or gcd(g, c) != 1:
                continue
            for y in roots.get(r, ()):
                b = 2*c*y % r
                if b % 2 == 0:
                    b -= r
                yield c, g, (r, b, (b*b+delta)//(4*r))


def original(delta):
    total = 0
    for v in range(1, isqrt(2*delta//5)+1, 2):
        rest = 2*delta-5*v*v
        u = isqrt(rest)
        total += u*u == rest and gcd(u, v) == 1
    return total


def class_checks(delta, roots, stats):
    vertices = {form: neighbors(form) for form in all_classes(delta)}
    seen = set()
    for form, (forward, back) in vertices.items():
        assert vertices[forward][1] == vertices[back][0] == form
        assert leading_pair(form) == sorted((forward[0], back[0]))
        if 16*form[0]**2 <= delta:
            assert by_minimum(form, forward) == by_minimum(form, back) == 0
            stats["small minima"] += 1
        stats["classes"] += 1
        if form in seen:
            continue
        cycle = []
        entry = form
        while entry not in seen:
            seen.add(entry)
            cycle.append(entry)
            entry = vertices[entry][0]
        assert entry == form
        size = len(cycle)
        assert sum(by_minimum(f, vertices[f][0]) for f in cycle) % 2 == size % 2
        stats["orbits"] += 1
        if size % 2:
            strict = sum(f[0] < min(leading_pair(f)) for f in cycle)
            weak = sum(f[0] <= min(leading_pair(f)) for f in cycle)
            stats["odd orbits"] += 1
            stats["strict errors"] += strict % 2 == 0
            stats["weak errors"] += weak % 2 == 0
            if size > 1 and strict % 2 == weak % 2 == 0 and not stats["example"]:
                print("Failed strict and weak", delta, [item[0] for item in cycle])
                stats["example"] += 1
            stats["nontrivial strict errors"] += size > 1 and strict % 2 == 0
            stats["nontrivial weak errors"] += size > 1 and weak % 2 == 0
    counts = Counter()
    paired = duplicate_control = 0
    observed = set()
    for c, g, raw in root_pairs(delta, roots):
        form = reduced(*raw)[0]
        forward, back = vertices[form]
        counts[form] += 1
        if not c:
            paired += by_minimum(form, forward)
            duplicate_control += by_minimum(form, forward)
            continue
        inverse = reduced(raw[0], -raw[1], raw[2])[0]
        counts[inverse] += 1
        value = valuation_parity(forward[0]) ^ valuation_parity(back[0])
        paired += value
        key = (c, g, abs(raw[1]))
        if key not in observed:
            duplicate_control += value
        observed.add(key)
        stats["pairs"] += 1
        for m in NORMS:
            actual = directions(forward, m)+directions(back, m)
            main = directions(raw, 2*m)
            extra = 0 if m % 2 else (1 if m % 4 == 0 else 2)*directions(raw, m//2)
            assert actual == main+extra
            stats["directions"] += 1
            stats["omitted half"] += main % 2 != actual % 2
    direct = sum(count*by_minimum(f, vertices[f][0]) for f, count in counts.items())
    assert direct % 2 == paired % 2 == original(delta) % 2
    stats["dropped duplicates"] += paired % 2 != duplicate_control % 2
    stats["discriminants"] += 1


def unreduced(delta, roots, stats):
    tally = Counter()
    for c, g, raw in root_pairs(delta, roots):
        if not c:
            continue
        for m in SQUARES:
            if 16*m >= delta:
                continue
            count = conic_directions(delta, c, g, raw[1], m)
            assert count == directions(raw, 2*m, False)
            if m == 1 and delta > 64:
                assert count == (raw[2] == 2)
            tally[m, c] += count
            stats["conic roots"] += 1
    reference = original(delta) % 2
    for m in SQUARES:
        if 16*m < delta:
            total = 0
            for c in range(1, isqrt(delta//20)+1):
                bit = direct_direction_bit(delta, c, m, stats)
                assert bit == tally[m, c] % 2
                total ^= bit
            assert total == reference
            stats["conic totals"] += 1


def descent(delta, stats):
    direct = original(delta)
    norms = 0
    for v in range(1, isqrt(delta//5)+1, 2):
        rest = (delta-5*v*v)//2
        u = isqrt(rest)
        norms += u*u == rest and gcd(u, v) == 1
    total = coprime = delta == 7
    for c in range(1, isqrt(7*delta//160)+1):
        square = 7*delta-160*c*c
        b = isqrt(square)
        if b*b != square:
            continue
        common = gcd(c, delta)
        weight = common == 1 or (common == 7 and delta % 49 == 0)
        lifts = 0
        for sign in (1, -1):
            u, rem = divmod(sign*b+20*c, 7)
            v = (8*c-sign*b)//7
            if not rem and gcd(u, v) == 1:
                assert delta == 2*u*u+5*v*v
                lifts += 1
        assert lifts % 2 == weight
        total += weight
        coprime += common == 1
        stats["solutions"] += 1
        stats["seven correction"] += weight and common == 7
        stats["two lifts"] += lifts == 2
    assert total % 2 == norms % 2 == direct % 2
    stats["coprime errors"] += (coprime-norms) % 2
    stats["norm checks"] += 1
    return norms % 2


def check_classes(first, stop, roots):
    stats = Counter()
    for delta in range(first, stop, 8):
        if delta % 5:
            class_checks(delta, roots, stats)
            unreduced(delta, roots, stats)
    print("Class range", first, stop-1, dict(stats))


def joined(lengths, roots):
    stats = Counter()
    for n in lengths:
        for z, delta in raw_labels(n):
            form = (1, 1, (delta+1)//4)
            for q in range(n):
                assert form == reduced(1 << q, -z, 1 << (n-q))[0]
                form = neighbors(form)[0]
                stats["chain steps"] += 1
            assert form[0] == 1
            unreduced(delta, roots, stats)
            descent(delta, stats)
    print("Joined lengths", lengths, dict(stats))


if __name__ == "__main__":
    small = root_table(2047)
    check_classes(7, 512, small)
    check_classes(519, 2048, small)
    joined((3, 5, 7, 9, 11, 13), root_table(1 << 15))
    joined((15,), root_table(1 << 17))
    extra = Counter()
    for delta in range(7, 32768, 8):
        if delta % 5:
            descent(delta, extra)
    print("Extended conic", dict(extra))
