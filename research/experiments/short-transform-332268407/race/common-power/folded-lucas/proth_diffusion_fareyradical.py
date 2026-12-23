"""Squarefree parts of the p=C=1 correction radii on the shorter D axis."""

from collections import Counter, defaultdict
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareywall import level_nodes
from proth_diffusion_strictsquare import H
from proth_diffusion_squarerange import roots


def squarefree(n):
    result = 1
    for p, e in fmpz(n).factor():
        if e % 2:
            result *= int(p)
    return result


def small_units():
    """The complete opposite-slope list at K=8."""
    candidates = []
    for a in range(32, 127):
        u = squarefree(a*a-1)
        if u % 8 != 1:
            continue
        b = isqrt((a*a-1)//u)
        assert a*a-u*b*b == 1
        candidates.append((a, b, u))
        assert a % 8 != 1 or b % 8 or not a % 3
    assert candidates == [(33, 8, 17), (41, 4, 105), (87, 4, 473), (105, 4, 689)]
    print("Possible (a,b,u) before legal-node restrictions", candidates)


def active(node, k):
    x, y, z = node
    value = z-((2 << k)-1)*x
    return int(value > 0 and value % 32 == 1)


def literal(node, k):
    """Enumerate the oriented p=C=1 rows and count genuine hits."""
    x, y, z = node
    size = 1 << k
    count = 0
    for s in range(-size, size):
        a = s*s-size*size
        rho = a*x+(a+1+2*s)*y+z
        if rho < 0 and rho % 32 in (1, 31):
            count += 1
    return count


def at_level(level, k):
    p = 1 << level
    groups = defaultdict(int)
    checked = 0
    for node in level_nodes(level):
        x, y, z = node
        d = x+y
        if not p//2 <= d <= p:
            continue
        assert y < z and d < y+z
        count = literal(node, k)
        assert bool(count) == (d % 8 == 1)
        assert count % 2 == active(node, k)
        checked += 1
        if count:
            groups[d] += count
    parts = Counter(squarefree(d*d-(p >> k)**2) for d in groups)
    assert max(parts.values(), default=0) <= (1 if k == 3 else 2)
    return checked, groups


def controls():
    total = 0
    for level in range(6, 17):
        checked, groups = at_level(level, 3)
        total += checked
        if level in (8, 12, 16):
            print("Level, legal D, odd groups", level, len(groups),
                  sum(c % 2 for c in groups.values()))
    print("Direct K=8 node comparisons", total)
    for t in (1, 2):
        level = 4*t+7
        k = 2*t+5
        a = 1 << (2*t+3)
        assert (1 << level) == 2*a*a
        checked, groups = at_level(level, k)
        ds = {a*a+(a-w)**2 for w in range(1, 1 << t, 2) if w % 16 in (1, 15)}
        assert all(groups[d] % 2 == 1 for d in ds)
        print("Balanced level, nodes, forced odd groups", level, checked, len(ds))

    t = 9
    a = 1 << (2*t+3)
    p = 2*a*a
    checked = forced = 0
    for w in range(1, 1 << t, 2):
        if w % 16 not in (1, 15):
            continue
        d = a*a+(a-w)**2
        factors = {}
        m = d
        for prime, exponent in fmpz(d).factor():
            for _ in range(exponent):
                factors[m] = int(prime)
                m //= int(prime)
        hits = []
        for root in roots(-1, d, factors):
            y = p*root % d
            if y % 2:
                continue
            x = d-y
            z, rem = divmod(p*p-x*y, d)
            assert not rem
            if active((x, y, z), 2*t+5):
                hits.append(x)
            checked += 1
        assert hits == [w*w]
        forced += 1
    print("Larger individual CRT groups and nodes", forced, checked)


def target():
    last = H-2
    # 1+ln(P) < 1+7*ell/10 < 2^26. The rectangle gives more than P/512 roots.
    assert 10+7*last < 10*(1 << 26)
    assert last-18-26 == 83_048_155
    t = 13_841_365
    level = 4*t+7
    k = 2*t+5
    assert k+level == H+1 and H//2+3 <= level <= H-2
    assert t-3 == 13_841_362 and t-4 == 13_841_361
    print("Last level, distinct-radical lower-bound exponent", last, last-44)
    print("Balanced level, k, odd-group and distinct-radical exponents", level, k, t-3, t-4)


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    small_units()
    controls()
    target()
    print("CPU seconds", round(process_time()-begin, 4))
