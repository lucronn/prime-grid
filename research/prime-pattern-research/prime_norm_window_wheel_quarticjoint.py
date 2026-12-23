"""Small checks for joint prime-necessary identities on the two quartic Euler bases."""

from collections import Counter, deque
from itertools import product
from math import gcd

from flint import fmpz

from prime_norm_window_wheel_quarticforced import field_checks, primes_below, rows
from prime_norm_window_wheel_quarticwitness import BASES, signed_endpoint


def local_witnesses():
    """Find a simple root that is a nonsquare, with -1 and 2 both squares."""
    panel = rows()
    field_checks(panel)
    shapes = {(v, t) for v, _ in panel for t in (-1, 1)}
    missing = shapes.copy()
    witnesses = {}
    for p in primes_below(4096):
        if p % 8 != 1:
            continue
        for x in range(1, p):
            if pow(x, p//2, p) != p-1:
                continue
            for t in (-1, 1):
                v0 = (-x*x-t*x-pow(x*x, -1, p)) % p
                for v in range((v0+239) % p-239, 240, p):
                    if (v, t) not in missing:
                        continue
                    if (4*x**3+3*t*x*x+2*v*x) % p:
                        witnesses[v, t] = p, x
                        missing.remove((v, t))
        if not missing:
            break
    assert len(witnesses) == 948 and not missing
    bases = (3, *BASES)
    for (v, t), (p, x) in witnesses.items():
        assert (x**4+t*x**3+v*x*x+1) % p == 0
        assert gcd(4*x**3+3*t*x*x+2*v*x, p) == 1
        assert all(pow(k*x % p, p//2, p) == p-1 for k in (1, -1, 2, -2))
        for b in bases:
            # A monic square with constant term one and cubic t has
            # linear coefficient ±t, which cannot be zero.
            leading = t*pow(2, -1, b) % b
            assert (2*leading-t) % b == 0
            assert all(2*leading*c % b for c in (1, -1))
    print("Local witnesses, largest prime, odd places", len(witnesses),
          max(p for p, _ in witnesses.values()), len(witnesses)*len(bases))


def compose(x, y, q):
    a, u, v, w = x
    c, i, j, k = y
    return (a*c % q, (u+a*i) % q, (v+a*j) % q, (w+a*k) % q)


def actions(q):
    """Compare a generated group to the full list and check the abelian quotient."""
    identity = (1, 0, 0, 0)
    inversion = (q-1, 0, 0, 0)
    generators = (inversion, (5, 0, 1, 0), (1, 1, 0, 0), (1, 0, 2, 0), (1, 0, 0, 1))
    found = {identity}
    todo = deque(found)
    while todo:
        left = todo.popleft()
        for right in generators:
            x = compose(left, right, q)
            y = compose(right, left, q)
            assert x[0] == y[0] and all((x[i]-y[i]) % 2 == 0 for i in (1, 2, 3))
            if x not in found:
                todo.append(x)
                found.add(x)
    expected = {(a, u, v, w) for a in range(1, q, 2) for u in range(q)
                for v in range(int(a % 8 in (3, 5)), q, 2) for w in range(q)}
    assert found == expected
    for i, g in enumerate(((1, 1, 0, 0), (3, 0, 1, 0), (1, 0, 0, 1)), 1):
        assert g in found
        first = compose(inversion, g, q)
        other = compose(g, inversion, q)
        shift = tuple((x-y) % q for x, y in zip(first[1:], other[1:], strict=True))
        assert shift == tuple(q-2 if j == i else 0 for j in (1, 2, 3))
    print("Action order and even translation order", q, len(found), (q//2)**3)


def grids(level):
    """Filter the complete parity coset before projecting to the two proof bases."""
    coset = list(product(range(1, level, 2), range(0, level, 2), range(0, level, 2)))
    checked = 0
    for a in range(level):
        allowed = [(u, v, w) for u, v, w in coset if (w-a*v) % level == 0]
        assert len(allowed) == (level//2)**2
        for s in range(3, level.bit_length()):
            q = 1 << s
            root = pow(5, 96//q, 97)
            assert pow(root, q//2, 97) == 96
            raw = Counter()
            trace = Counter()
            for u, v, w in allowed:
                assert (w-a*v) % q == 0
                y, z = pow(root, u, 97), pow(root, u+v, 97)
                assert pow(y, q//2, 97) == pow(z, q//2, 97) == 96
                raw[y, z] += 1
                trace[(y+pow(y, -1, 97)) % 97, (z+pow(z, -1, 97)) % 97] += 1
            assert len(raw) == (q//2)**2 and set(raw.values()) == {(level//q)**2}
            assert len(trace) == (q//4)**2 and set(trace.values()) == {4*(level//q)**2}
            for t in {t for t, _ in trace}:
                for _ in range(s-2):
                    t = (t*t-2) % 97
                assert t == 0
            assert all(pow(y, q//2, 97) != 1 for y, _ in raw)
            assert sum(y == z for y, z in raw) == q//2
            assert sum(y == z for y, z in trace) == q//4
            checked += len(allowed)
    print("Level, projected points including multiplicities", level, checked)


def relation(a, t, v, check_both=False):
    x = 1 << a
    n = x**4+t*x**3+v*x*x+1
    assert n % 96 == 65 and abs(t*x+v) < x*x and t*x+v != 2
    y = pow(3, (n-1)//8, n)
    passes = pow(y, 4, n) == n-1
    if check_both:
        assert passes == bool(fmpz(n).is_prime())
    if not passes:
        return None
    z = pow(6, (n-1)//8, n)
    assert pow(z, 4, n) == n-1
    assert signed_endpoint(a, t, v, n, 3) == -x*x
    if check_both:
        assert signed_endpoint(a, t, v, n, 6) == -x*x
    flags = (z == y, z == n-y, y*z % n == 1, y*z % n == n-1)
    assert sum(flags) == 1
    return flags.index(True)


def physical():
    for v, heights in ((13, (8, 20, 52, 62)), (25, (6, 28, 70, 86))):
        labels = [relation(a, -1, v, True) for a in heights]
        assert sorted(labels) == list(range(4))
        print("Agent examples, v and relation indices", v, labels)
    totals = Counter()
    groups = Counter()
    complete = []
    by_four = {}
    for v, t, residue in product(range(1, 240), (-1, 1), range(8)):
        if v == 2 or (v+t*(-1)**residue) % 3:
            continue
        found = {}
        combined = by_four.setdefault((v, t, residue % 4), {})
        for a in range(8+residue, 129, 8):
            assert (1 << a) % 96 == (1 << (8+residue)) % 96
            label = relation(a, t, v)
            totals[label] += 1
            if label is not None:
                found.setdefault(label, a)
                combined.setdefault(label, a)
        groups[len(found)] += 1
        if len(found) == 4:
            complete.append((v, t, residue, tuple(found[i] for i in range(4))))
    print("Actual tests, outcomes, group coverage, first two complete",
          sum(totals.values()), dict(totals), dict(groups), complete[:2])
    pooled = [(*key, tuple(found[i] for i in range(4)))
              for key, found in by_four.items() if len(found) == 4]
    print("Modulo-four coverage and first two complete",
          Counter(map(len, by_four.values())), pooled[:2])
    for v, t, residue, heights in pooled[:2]:
        for i, a in enumerate(heights):
            assert a % 4 == residue and relation(a, t, v, True) == i
    for v, t, residue, heights in complete[:2]:
        for i, a in enumerate(heights):
            assert a % 8 == residue and relation(a, t, v, True) == i


if __name__ == "__main__":
    local_witnesses()
    for q in (8, 16):
        actions(q)
    for q in (8, 16, 32):
        grids(q)
    physical()
