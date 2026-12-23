"""Check 5-adic interpolation nodes from the composite witnesses in result.json.

For any y and any chosen node c, at each power 5^k the number of other nodes
congruent to y is at least the number congruent to c. This is automatic if
classes differ by at most one in size. Consequently each Lagrange cardinal
coefficient at y is 5-integral. The monic nodal polynomial has valuation at
least sum floor(n/5^k) everywhere. Replay with python3 -B interpolation.py.
"""
from fractions import Fraction
import json
from math import factorial, prod
import sys

import numpy as np

from verify import FACTORS, HERE, RESULT, check, digest

OUTPUT = HERE/"interpolation.json"


def balanced(values):
    """Choose evenly distributed nodes in all 5-power projections simultaneously."""
    modulus = 5
    while True:
        slots, first = np.unique(values%modulus, return_index=True)
        if len(slots) < modulus:
            break
        modulus *= 5

    # A missing class forces a balanced subset to use at most one node per
    # slot at this depth. Each parent takes equal loads from its five
    # children and at most one extra from each child with capacity left.
    available = np.zeros(modulus, dtype=np.int64)
    available[slots] = 1
    layers = [available]
    while len(available)>1:
        children = available.reshape(5,-1)
        available = np.minimum(children, children.min(axis=0)+1).sum(axis=0)
        layers.append(available)

    # Split requested counts into balanced loads. If a parent requests
    # fewer nodes than its computed capacity, the same split still works.
    wanted = layers.pop()
    while layers:
        children = layers.pop().reshape(5,-1)
        base, spare = divmod(wanted, 5)
        free = children > base
        take = free & (np.cumsum(free,axis=0) <= spare)
        parts = base + take
        check(np.all(parts <= children) and np.array_equal(parts.sum(axis=0),wanted),
              "infeasible selection")
        wanted = parts.ravel()
    nodes = np.sort(values[first[wanted[slots] == 1]])
    verify_balanced(nodes, modulus)
    return nodes


def verify_balanced(nodes, modulus):
    level = 5
    while level <= modulus:
        counts = np.bincount(nodes%level, minlength=level)
        check(int(counts.max()-counts.min()) <= 1, "unbalanced 5-adic layer")
        level *= 5
    # Distinctness at this layer implies it at every higher power.
    check(len(nodes) > 0 and counts.max() == 1, "duplicate nodes")


def valuation(n):
    check(n != 0, "unbounded valuation")
    s = 0
    while n%5 == 0:
        s += 1
        n //= 5
    return s


def precision(n):
    s = 0
    while n:
        n //= 5
        s += n
    return s


def controls(all_nodes):
    """Exact rational cardinal coefficients and polynomial remainders on small sets."""
    evaluations = 0
    for length in [7,14,25,31]:
        # Distinct translates by multiples of 125 keep lower residues unchanged.
        nodes = [i+125*int(all_nodes[i]) for i in range(length)]
        verify_balanced(np.array(nodes),125)
        check(precision(length)==valuation(factorial(length)), "Legendre formula")
        coeffs = [prod(x-y for y in nodes if y!=x) for x in nodes]
        for z in range(-6,13):
            poly = prod(z-x for x in nodes)
            check(valuation(poly) >= precision(length), "monic valuation")
            weights = [Fraction(poly, (z-x)*den) for x,den in zip(nodes,coeffs,strict=True)]
            check(all(w.denominator%5 for w in weights), "nonintegral weight")
            check(sum(weights) == 1, "loss of constants")
            check(sum(w*x**(length-1) for w,x in zip(weights,nodes,strict=True))
                  == z**(length-1), "interpolation")
            check(z**length-sum(w*x**length for w,x in zip(weights,nodes,strict=True))
                  == poly, "monic remainder")
            evaluations += len(nodes)
    return evaluations


def analyze():
    result = json.loads(RESULT.read_bytes())
    raw = FACTORS.read_bytes()
    check(digest(raw)==result["factors_sha256"], "factor list changed")
    c = np.unique(np.frombuffer(raw,"<u4")[::2]).astype(np.int64)
    check(digest(c.astype("<u4").tobytes())==result["indices_sha256"], "indices changed")
    complete = np.bincount(c%15625, minlength=15625)
    check(complete.min() > 0, "missing residue")
    experiments = {}
    for branches in [1,4,32,128]:
        blocks = [balanced(c[c%branches==r]//branches) for r in range(branches)]
        n = min(map(len,blocks))
        check(precision(n) >= 48, "insufficient fixed-point precision")
        experiments[str(branches)] = dict(smallest_n=n, largest_n=max(map(len,blocks)),
            guaranteed_precision=precision(n), denominator_exponent=precision(n)-48,
            nodes_sha256=digest(np.concatenate(blocks).astype("<u4").tobytes()))
        if branches == 1:
            checks = controls(blocks[0])
    return dict(count=len(c), classes=len(complete), minimum=int(complete.min()),
                maximum=int(complete.max()), simple_precision=precision(len(complete)),
                cardinal_checks=checks, branch_counts=experiments)


if __name__ == "__main__":
    check(sys.argv[1:] in ([],["--record"]), "use --record or no argument")
    report = analyze()
    if sys.argv[1:]:
        with OUTPUT.open("x") as f:
            json.dump(report,f,indent=2)
            f.write("\n")
    check(report==json.loads(OUTPUT.read_bytes()), "interpolation controls changed")
    print(json.dumps(report,indent=2))
