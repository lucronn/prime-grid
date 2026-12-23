"""Projection capacity on the signed norm graph and the fixed input law."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt

from prime_norm_half_jump import first, second
from prime_norm_half_rounds import LOW, PAIR, U, V, WHEEL


def wheel_differences():
    stats = Counter()
    for p in range(5, 98, 2):
        if any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        for target in (1, 2, p-1):
            points = [(x, y) for x in range(p) for y in range(p)
                      if (4*x*x+3*y*y) % p == target]
            size = p-1 if p % 3 == 1 else p+1
            assert len(points) == size
            differences = Counter(((x-a) % p, (y-b) % p)
                                  for x, y in points for a, b in points)
            assert differences.pop((0, 0)) == size
            assert sum(count == 1 for count in differences.values()) == size
            assert len(differences)*2 == size**2
            assert 2*(len(differences)+1)*(p-1)**2 <= p**4
            stats["conics"] += 1
            stats["ordered pairs"] += size**2
    print("local differences", dict(stats))


def graph_tests():
    stats = Counter()
    for bits in range(5, 8):
        modulus = 2**bits
        inverse = {second(s) % modulus: s for s in range(modulus)}
        for shared in (bits-2, bits-1):
            levels = 2**(bits-shared)
            table = [(r, inverse[(3+2**shared*j-first(r)) % modulus], j)
                     for r in range(modulus) for j in range(levels)]
            masks = [(a, 1) for a in range(modulus)]
            masks.extend((1, b) for b in range(0, modulus, 2))
            for a, b in masks:
                lines = defaultdict(list)
                for r, s, slot in table:
                    lines[(a*r+b*s) % modulus].append((r, slot))
                stats["projections"] += 1
                for group in lines.values():
                    if len(group) < 3:
                        continue
                    stats["unseparated"] += 1
                    for triple in combinations(group, 3):
                        pairs = list(combinations(triple, 2))
                        for (x, i), (y, j) in pairs:
                            need = bits if i == j else shared
                            if (x-y) % (2**(need//2)) == 0:
                                break
                        else:
                            raise AssertionError("three separated points on one line")
                        stats["triples"] += 1
                        stats["mixed"] += len({j for _, j in triple}) == 2
    # Multiplying both coefficients by a large two-part can join many
    # well-separated keys by silently changing the requested precision.
    assert len({64*r % 128 for r in (0, 2, 4)}) == 1
    assert len({r % 8 for r in (0, 2, 4)}) == 3
    print("projection tests", dict(stats))


def displacement_test():
    stats = Counter()
    for k in (9, 10, 11):
        width, height = 2**(k-2), 2**(k-3)
        key = 2**((k-3)//2)
        common = 2*key
        inverse = {second(s) % common: s for s in range(common)}
        for wheel in (1, 5, 35):
            step = common*wheel
            base = next(v for v in range(key-1, step, common)
                        if gcd(31+32*v, wheel) == 1)
            records = defaultdict(list)
            for r in range(-width//2, width//2):
                y = inverse[(base-first(r)) % common]
                for s in range(-height//2+y, height//2, common):
                    index, rest = divmod(first(r)+second(s)-base, step)
                    if not rest and 0 <= index < 256:
                        records[index % 32, r % key].append((index, r, s))
                        stats["records"] += 1
            by_line = defaultdict(list)
            for group in records.values():
                for (i, r, s), (j, t, z) in combinations(group, 2):
                    dx, dy = (t-r)//key, (z-s)//key
                    assert (z-s) % key == 0 and dx*dy
                    g = gcd(dx, dy)
                    a, b = dx//g, dy//g
                    assert a % 2 and b % 2
                    bias = (j-i)*step
                    assert bias == key*g*((4*r+1)*a+(48*s+9)*b+key*g*(2*a*a+24*b*b))
                    by_line[dx, dy, j-i].append((r, s))
                    stats["same label"] += i == j
                    stats["other completion"] += i != j
            for (dx, dy, _), starts in by_line.items():
                g = gcd(dx, dy)
                a, b = dx//g, dy//g
                r, s = starts[0]
                content = gcd(a, 12*b)
                assert content in (1, 3)
                dr, ds = 12*b//content, -a//content
                assert len({(first(r+dr*t)+second(s+ds*t)) % common
                            for t in range(common)}) == common
                assert all((x-r)*a == -(y-s)*12*b for x, y in starts)
                stats["missed by full step"] += sum((y-s) % (common*abs(a)) != 0 for _, y in starts)
                assert all((y-s) % (common*abs(ds)) == 0 for _, y in starts)
                assert len(starts) <= 1+3*width//(common*max(abs(a), abs(b)))
                stats["lines"] += 1
    print("same slot", dict(stats))
    assert stats["same label"] and stats["other completion"]


def line_through(q, p, r):
    x, y = p
    dx, dy = r[0]-x, r[1]-y
    g = gcd(dx, dy)
    a, b = (dy//g, -dx//g) if g else (1, 0)
    return a, b, (a*x+b*y) % q


def assigned_coverage(a, b, size, capacity):
    # Count covered pairs of hidden words among size**2 equally likely pairs.
    if a < b:
        a, b = b, a
    a = min(a, capacity)
    used = min(b, capacity-a)
    return a*size+(size-a)*used


def packing():
    stats = Counter()
    for size in range(1, 33):
        for a, b in product(range(size+1), repeat=2):
            actual = assigned_coverage(a, b, size, size)
            optimum = max(i*size+(size-i)*min(b, size-i) for i in range(a+1))
            assert actual == optimum
            assert 4*actual >= 4*(a+b)*size-5*a*b
            stats["optimal"] += 1
            stats["sharp"] += a*b > 0 and 4*actual == 4*(a+b)*size-5*a*b
    # All hypothetical completions have positive records in this toy menu.
    # The point at each success is supplied to the packing algorithm.
    records = []
    for r, s in product(range(-8, 8), range(-4, 4)):
        label = 31+32*(first(r)+second(s))
        if label % 96 == 31 and all(label % d for d in range(2, isqrt(label)+1)):
            records.append((r, s))
    assert len(records) >= 8
    for a, b in product(range(5), repeat=2):
        candidates = [records[:a], records[4:4+b]]
        candidates.sort(key=len, reverse=True)
        chosen = (candidates[0]+candidates[1])[:4]
        queries = []
        for i in range(0, len(chosen), 2):
            queries.append(line_through(32, chosen[i], chosen[min(i+1, len(chosen)-1)]))
        hits = 0
        for i, j in product(range(4), repeat=2):
            active = [row[z] for row, z in zip(candidates, (i, j)) if z < len(row)]
            hits += any((u*r+v*s-c) % 32 == 0 for u, v, c in queries for r, s in active)
        assert hits >= assigned_coverage(a, b, 4, 4)
        stats["draws"] += 16
    assert stats["sharp"]
    print("packing", dict(stats))


def fractional_packing():
    stats = Counter()
    for size in range(1, 21):
        for a, b, capacity in product(range(size+1), range(size+1), range(2*size+1)):
            packed = assigned_coverage(a, b, size, capacity)
            assert packed == max(i*size+(size-i)*min(b, capacity-i)
                                 for i in range(min(a, capacity)+1))
            stats["allocation"] += 1
    size = 256
    for cap in (237, 474):
        for a, b in product(range(size+1), repeat=2):
            missed = (a+b)*size-assigned_coverage(a, b, size, cap)
            if max(a, b) <= cap:
                assert 4*cap*size*missed <= (4*size**2+cap**2)*a*b
                stats["light"] += 1
            else:
                high = size*(a*(a > cap)+b*(b > cap))-a*b*(min(a, b) > cap)
                assert size*(missed-a*b) <= (size-cap)*high
                stats["heavy"] += 1
                stats["light bound fails"] += 4*cap*size*missed > (4*size**2+cap**2)*a*b
    assert stats["light bound fails"]
    for z in range(101):
        surplus = (z-1)*(z-2)//2 if z >= 3 else 0
        assert int(z > 0) == z-z*(z-1)//2+surplus
        assert z <= 2*int(z > 0)+surplus
    width = 2**21
    a = 2*U-2*PAIR+PAIR/width
    b = U-PAIR/2+PAIR/(2*width)
    joint = V*a-U*(V-b)
    loss = Fraction(".002002")+Fraction(1, 2**60)
    f = Fraction(237, 256)
    kappa = 1/f+f/4
    assert kappa-f <= (1-f)*3/(2*V)
    assert (1-3*V/2) > 0 and 1-2*V > 0
    net = f*(a+b-joint)-loss
    assert net > Fraction(".50093426")
    large_kappa = 1/(2*f)+f/2
    assert 1-3*large_kappa*V/2 > 0 and 1-large_kappa*U > 0
    twice = a+b-large_kappa*joint-loss
    assert twice > Fraction(".54094908")
    print("fractional packing", dict(stats), float(net), float(twice),
          "days per bit at 320 GB/s", float(f*2**67/(8*320*10**9*86400)))


def anchor_shifts():
    stats = Counter()
    for length, block, cut in [(32, 8, 8), (64, 16, 4)]:
        for i, j in combinations(range(4), 2):
            for a, slope in product(range(length), range(block)):
                z = a+i*slope
                assert 0 <= z < length+4*block
                for other in range(a % cut, length, cut):
                    offset = (other-a)//cut
                    assert abs(offset) < length//cut
                    assert other+j*slope == z+(j-i)*slope+offset*cut
                    stats["translated comparisons"] += 1
                    stats["outside"] += not 0 <= z+offset*cut < length
    assert stats["outside"]
    print("anchor shifts", dict(stats))


def physical():
    k, slots = 166096420, 23
    p, shared = k-3, 117521795
    b, c = p//2, shared//2
    u, v = k-2-b, k-3-b
    assert (u, v, c) == (83048210, 83048209, 58760897)
    assert 48574163 < v and shared > u
    assert (1/(3*WHEEL))**2 < 2**7
    for hidden in (70, 179, 1000000, 1031993):
        assert shared+k+400-hidden >= p
        main = u+v+3+10-2063687+hidden+1+slots+hidden-k-400
        tail = u+k-2-shared+33+hidden+1+slots+hidden-k-400
        cross = 2*hidden+50-c
        print("hidden, wheel, line rounding tail, cross", hidden, main, tail, cross)
        assert max(main, tail, cross) <= -65
        if hidden == 1000000:
            assert max(main, tail, cross) <= -64051
    upper = 2/(WHEEL*179*LOW)+Fraction(1, 2**111)+Fraction(1, 2**64)
    assert upper < Fraction(".497513")
    # Conditional on slope the two rows are independent. Keep the pair
    # debits outside the conditioning, using uniform bounds on first moments.
    w = V
    a = 2*w
    v_loss = 2*(V-U)+2*PAIR
    w_loss = V-U+PAIR/2
    net = a+w-5*a*w/4-(1-5*w/4)*v_loss-w_loss-Fraction(".002002")-Fraction(1, 2**60)
    assert 0 <= 1-5*a/4 and net > Fraction(".50174429")
    print("empty-guess upper, ideal packing lower", float(upper), float(net))


if __name__ == "__main__":
    physical()
    wheel_differences()
    graph_tests()
    displacement_test()
    packing()
    fractional_packing()
    anchor_shifts()
