"""Local odd-square carry lines and primitive lifts at a signed address."""
from collections import Counter, defaultdict
from math import gcd, isqrt


def root(t, q):
    """The 1 mod 4 root of 2t²+5v² = -1 modulo 2q²."""
    v, bit = 1, 4
    while bit < q*q:
        if (1+2*t*t+5*v*v) & (2*bit):
            v += bit
        bit *= 2
    assert not (1+2*t*t+5*v*v) % (2*q*q)
    return v


def check_lines(m, stats):
    q = 1 << m
    mask = q-1
    heads = range(1, q, 4)
    roots = {t: root(t, q) for t in heads}
    lines = {}
    for t, v in roots.items():
        slope = -2*t*pow(5*v, -1, q) % q
        lines[t] = (v % q, v//q, slope)
    total = 0
    for d in range(4, q, 4):
        jump = 2*(d & -d)
        seen = set()
        compatible = 0
        for t in heads:
            other = t+d
            gap = roots[other % q]-roots[t]
            if other >= q:
                gap += lines[other % q][2]*q
            assert (gap & -gap) == jump
            value = (gap//jump) % q
            assert value not in seen
            seen.add(value)
            if other < q:
                slope = lines[other][2]-lines[t][2]
                assert gcd(slope, q) == jump
                compatible += (lines[other][1]-lines[t][1]) % jump == 0
        assert len({x % 4 for x in seen}) == 1
        limit = 0 if jump == q else min(q//(2*jump), (q-d)//4)
        assert compatible <= limit
        total += jump*compatible
        stats["fixed steps"] += 1
    hist = [0]*q
    for t, (v, carry, slope) in lines.items():
        wrong = -t*pow(5*v, -1, q) % q
        stats["line slots"] += q
        stats["wrong carry"] += q if carry else 0
        stats["wrong slope"] += q-gcd(wrong-slope, q)
        for a in range(q):
            b = (carry+slope*a) & mask
            x, y = t+q*a, v+q*b
            assert (1+2*x*x+5*y*y) % (2*q*q) == 0
    best = None
    for a in range(q):
        keys = defaultdict(list)
        for t, (_, carry, slope) in lines.items():
            keys[(carry+slope*a) & mask].append(t)
        hist[a] = sum(len(row)*(len(row)-1)//2 for row in keys.values())
        if best is None or hist[a] < best[0]:
            best = hist[a], a, keys
    assert sum(hist) == total
    assert 128*total <= q*(15*q-128)
    _, a, keys = best
    unique = sum(len(group) == 1 for group in keys.values())
    assert len(keys)*128 >= 17*q+128 and unique*64 >= q+128
    print("m, mean pair count, best a, rank witness, singleton columns",
          m, total/q, a, len(keys), unique)
    return a, keys, lines


def check_lifts(m, a, keys, lines, stats):
    q = 1 << m
    depth = 4*((2*m+21)//4)+1
    k = depth+15
    start = 1+27*(1 << depth)
    assert start % 5 == 0
    positions = [start+j*(1 << (k-3)) for j in range(-22, 23)]
    norms = [(1 << (2*k+3))-z*z for z in positions if z % 5 in (0, 1, 4)]
    assert len(norms) == 27
    target = max(norms)
    tolerance = 1 << (k+2*m+12)
    assert min(abs(u-v) for u in norms for v in norms if u != v) > tolerance
    common = a+(1 << (k-4-m))
    representatives = {row[0] for row in keys.values()}
    for b, group in keys.items():
        t = group[0]
        u = t+q*common
        limit = isqrt((target-2*u*u)//5)
        high = b+q*((limit-lines[t][0]-q*b)//(q*q))
        while gcd(u, lines[t][0]+q*high) != 1:
            high -= q
        assert high > 0 and limit-(lines[t][0]+q*high) < 128*q*q
        count = 0
        for other, (v, _, _) in lines.items():
            x, y = other+q*common, v+q*high
            actual = 2*x*x+5*y*y
            hits = sum(0 <= n-actual < tolerance and (n-actual) % (2*q*q) == 0
                       for n in norms) if gcd(x, y) == 1 else 0
            if other in representatives:
                assert hits == int(other == t)
                stats["matrix entries"] += 1
            count += hits
        if len(group) == 1:
            assert count == 1
            stats["primitive singleton columns"] += 1
        stats["primitive lifts"] += 1


if __name__ == "__main__":
    stats = Counter()
    for m in range(5, 11):
        a, keys, lines = check_lines(m, stats)
        if m <= 8:
            check_lifts(m, a, keys, lines, stats)
    print(dict(stats))
