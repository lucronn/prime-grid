"""Check the ternary terminals and price explicit schedules per packed digit."""

from collections import Counter
from itertools import product
from math import log2
from random import Random

from gfn_discovery_odd_189_cost import reference
from gfn_discovery_trits import LEFT, N, RIGHT, first, second


WIDTHS = (2, 4, 8)
FIELDS = LEFT+RIGHT


def root_of_order(q, order):
    for seed in range(2, q):
        root = pow(seed, (q-1)//order, q)
        if pow(root, order//2, q) == q-1:
            return root
    raise ValueError("Missing power of two root")


def ordered_cube(x, beta, q):
    size = len(x)
    out = [0]*size
    for i, j, k in product(range(size), repeat=3):
        wraps, loc = divmod(i+j+k, size)
        out[loc] += x[i]*x[j]*x[k]*beta**wraps
    return [v % q for v in out]


def split_cube(x, beta, q, swapped=False):
    """Use Y=X², Y^m=beta. Reuse the weighted left input on every wrap."""
    even, odd = x[::2], x[1::2]
    m = len(even)
    counts = Counter()

    def weighted(row, start):
        counts["weights"] += m-start
        return [None]*start+[beta*v % q for v in row[start:]]

    def dot(left, wrap, right, square=False, shift=0):
        out = [0]*m
        for i in range(m):
            for j in range(i+1 if square else m):
                pos = i+j+shift
                v = wrap[i] if pos >= m else left[i]
                out[pos % m] += v*right[j]*(2 if square and i != j else 1)
                counts["raw"] += 1
        return [v % q for v in out]

    u = weighted(even, 1)
    v = weighted(odd, min(m-1, 1))
    p = dot(even, u, even, square=True)
    t = dot(odd, v, odd, square=True, shift=1)
    if swapped:
        p, t = t, p
    a, b = [], []
    for r, s in zip(p, t, strict=True):
        g = r+s
        a.append((g+2*s) % q)
        b.append((g+2*r) % q)
    out = [0]*(2*m)
    out[::2] = dot(even, u, a)
    out[1::2] = dot(odd, v, b)
    return out, (counts["raw"], counts["weights"])


def divide(cube, base, beta, q):
    """Prefix division in X^D=beta. Check (B-X)z directly."""
    size = len(cube)
    if base % q:
        partial = []
        total = 0
        for i, x in enumerate(cube):
            total = (total+x*pow(base, i, q)) % q
            partial.append(total)
        correction = beta*total*pow(pow(base, size, q)-beta, -1, q) % q
        z = [(v+correction)*pow(base, -i-1, q) % q for i, v in enumerate(partial)]
    else:
        z = [-x % q for x in cube[1:]]+[-cube[0]*pow(beta, -1, q) % q]
    assert [(base*x-(z[i-1] if i else beta*z[-1])) % q
            for i, x in enumerate(z)] == cube


def terminals():
    rng = Random(20261222613)
    bases = (first().radix**2, second().radix**2)
    schedule = {}
    cases = Counter()
    for q, size in product(FIELDS, WIDTHS):
        order = 2*N//size
        if (q-1) % order:
            continue
        beta = root_of_order(q, order)
        for root in (beta, -beta):
            for _ in range(3):
                x = [rng.randrange(q) for _ in range(size)]
                expected = ordered_cube(x, root, q)
                actual, cost = split_cube(x, root, q)
                assert actual == expected and schedule.setdefault(size, cost) == cost
                assert split_cube(x, -root, q)[0] != expected
                assert split_cube(x, root, q, swapped=True)[0] != expected
                cases[size] += 1
                if q in LEFT:
                    for base in bases:
                        divide(actual, base, root, q)
                        cases["rotation" if base % q == 0 else "prefix"] += 1
    assert schedule == {2: (4, 1), 4: (14, 2), 8: (52, 6)}
    print("Terminal cubes, both faults per cube, divisions", dict(cases), schedule)
    return schedule


def carry(wide, fee, compressed, paired):
    shared = 11+5+(1+6 if compressed else 2)
    rows = 121+11+12+2+22+(132 if compressed else 154)
    pairs = 121+10+11+(132 if compressed else 154)
    ordinary = 2*(11+11+33)+1
    if paired:
        return (rows+shared)*wide+ordinary+2*pairs*fee
    return (rows+pairs)*wide+ordinary


def prices(schedule):
    for wide, fee in product((1, 2), (0, .5)):
        binary = reference(wide)/(2*N)-11+fee*(88+36*11)
        allowance = 2*log2(3)*binary

        def transform(size):
            raw, weights = schedule[size]
            return ((20-log2(size))*(3.5+2*fee)+.5+4
                    +(wide*raw+3*weights)/size)

        choices = [min((transform(size), size) for size in WIDTHS
                       if (q-1) % (2*N//size) == 0) for q in FIELDS]
        wings = sum(cost for cost, _ in choices)
        raw = carry(wide, fee, compressed=False, paired=True)
        smaller = carry(wide, fee, compressed=True, paired=True)
        print("Wide, add, control, allowance, transforms, widths",
              wide, fee, binary, allowance, wings, dict(Counter(s for _, s in choices)))
        for label, cost in (("paired", raw), ("shorter", smaller)):
            total = wings+cost
            print(label, "carry, margin, excess %", cost, allowance-total,
                  100*(total/allowance-1))

        if fee == .5:
            assert wings+raw > allowance
            if wide == 2:
                assert wings+smaller > allowance
                continue
            # Price the w=1 edge with all dots unpaired on both arms.
            assert all(size == 8 for _, size in choices)
            direct = carry(wide, fee, compressed=False, paired=False)
            compact = carry(wide, fee, compressed=True, paired=False)
            matched = allowance-2*log2(3)*7
            mix = 3*fee*len(FIELDS)/2
            low = 22*fee+2
            # At most five fields divide C. Charge those only a wrapped rotation.
            prefix = (17*(3+fee*(7+8))+5*3)/8
            print("Unpaired direct/compact, room vs paired, room vs unpaired",
                  direct, compact, allowance-wings-compact, matched-wings-compact)
            for label, cost, extra in (("direct", direct, mix+prefix),
                                       ("compact", compact, mix+prefix+low)):
                total = wings+cost+extra
                assert total > allowance > matched
                print(label, "extras, deficit vs paired, deficit vs matched, matched excess %",
                      extra, total-allowance, total-matched, 100*(total/matched-1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable terminal and pricing checks")
    prices(terminals())
