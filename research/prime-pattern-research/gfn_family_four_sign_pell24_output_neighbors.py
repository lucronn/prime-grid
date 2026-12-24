"""Check disjoint Pell output costs on each optimum and its unit neighbors.

Read 151 whitespace-separated primitive sextuples on stdin. Python 3.10+,
standard library. The score counts field products before preparation.
Reoptimize all five rows and pivots for each neighbor. On ties keep one
witness. Symmetry compares minimum cost, regardless of the chosen forms.
"""

import sys
from collections import Counter
from itertools import combinations
from math import gcd, prod


M = 1 << 18
T_LIMIT = 2615
SLOTS = range(6)
FIELDS = (2070, 2067, 2049, 2015, 2010)
Q = tuple(1+2*M*t for t in (2105, 2102, 2097, 2090, 2084, 2081))
C = tuple(prod(Q)//q for q in Q)
NAMES = "ABCDEF"


def groups(weights, p):
    """Use full cofactors modulo p. Yield each legal signed non-singleton."""
    for i, j in combinations(weights, 2):
        mask = (1 << i) | (1 << j)
        for a, b in ((1, 1), (1, 2), (2, 1)):
            # w_i / a must agree with w_j / b up to sign.
            x, y = b*weights[i] % p, a*weights[j] % p
            if x != y and x+y != p:
                continue
            pair = ((i, a), (j, b if x == y else -b))
            yield mask, pair
            if a == b:
                for k, w in weights.items():
                    if k > j and (w == x or w+x == p):
                        yield mask | (1 << k), pair+((k, 1 if w == x else -1),)


def row(scales, p, h):
    """Keep the fewest groups for each covered subset. Other inputs are singletons."""
    weights = {i: scales[i]*(C[h]-C[i]) % p for i in SLOTS if i != h}
    head = M*C[h] % p
    assert all(w not in (0, head, p-head) for w in weights.values())
    dp = {0: ()}
    for mask, form in groups(weights, p):
        for covered, chosen in list(dp.items()):
            if covered & mask:
                continue
            merged = covered | mask
            if merged not in dp or len(chosen)+1 < len(dp[merged]):
                dp[merged] = chosen+(form,)
    return min((6-mask.bit_count()+len(forms), h, forms) for mask, forms in dp.items())


def plan(scales):
    assert min(scales) > 0 and sum(scales) <= T_LIMIT
    return tuple(min(row(scales, 1+2*M*t, h) for h in SLOTS) for t in FIELDS)


def cost(rows):
    return sum(n for n, _, _ in rows)


def expression(form):
    terms = []
    for i, a in form:
        sign = "+" if a > 0 else "-"
        terms.append(sign+("2" if abs(a) == 2 else "")+NAMES[i].lower())
    return "".join(terms).lstrip("+")


def show_witness(scales, lower, upper):
    print("First F asymmetry, original vector", scales)
    for delta, rows in ((-1, lower), (0, plan(scales)), (1, upper)):
        print("F, total products", scales[-1]+delta, cost(rows))
        for field, (n, pivot, forms) in zip(FIELDS, rows, strict=True):
            if forms:
                print("  Field, products, pivot, groups", field, n, NAMES[pivot], *map(expression, forms))


def main():
    primitive = [tuple(map(int, line.split())) for line in sys.stdin if line.strip()]
    assert len(primitive) == len(set(primitive)) == 151
    assert all(len(v) == 6 and min(v) > 0 and sum(v) <= T_LIMIT and gcd(*v) == 1 for v in primitive)
    panel = [tuple(k*x for x in v) for v in primitive for k in range(1, T_LIMIT//sum(v)+1)]
    panel.sort(key=lambda v: (sum(v), v))
    assert len(panel) == len(set(panel)) == 193
    assert all(cost(plan(v)) == 23 for v in panel)
    first = None
    total = Counter()
    changed = set()
    # All twelve unit neighbors of every setting remain inside the guard.
    assert min(map(min, panel)) > 1 and max(map(sum, panel)) < T_LIMIT
    print("Slot, minus products, plus products, asymmetric settings")
    for i in SLOTS:
        pairs = Counter()
        for index, v in enumerate(panel, 1):
            lower = plan(v[:i]+(v[i]-1,)+v[i+1:])
            upper = plan(v[:i]+(v[i]+1,)+v[i+1:])
            left, right = cost(lower), cost(upper)
            pairs[left, right] += 1
            if left != right:
                changed.add(v)
                print("  Asymmetric pair", index, NAMES[i], v, left, right)
                if i == 5 and first is None:
                    first = v, lower, upper
        minus, plus = Counter(), Counter()
        for (x, y), count in pairs.items():
            minus[x] += count
            plus[y] += count
        asymmetric = sum(n for (x, y), n in pairs.items() if x != y)
        print(NAMES[i], dict(sorted(minus.items())), dict(sorted(plus.items())), asymmetric)
        total.update(pairs)
    asymmetric = sum(n for (x, y), n in total.items() if x != y)
    assert sum(total.values()) == 1158 and asymmetric == len(changed) == 10
    print("Pairs, asymmetric, settings with asymmetry", sum(total.values()), asymmetric, len(changed))
    assert first and first[0] == (570, 304, 297, 60, 85, 33)
    show_witness(*first)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact checks")
    main()
