"""Find all compatible pairs in the two carry matrices of the fourth-power grid."""

from fractions import Fraction as F
from itertools import combinations, product
from functools import cache

from flint import fmpz
from gmpy2 import legendre

import gfn_discovery_rotated_recover as reference
from gfn_discovery_parity_check import GUARD, HIGH, LIMIT, LOW, N, ORDER, R, center, output_limit
from gfn_discovery_rotated_carry import FIXED, S, T, VARIABLE


M = 1 << 15
MU = F(3*T, LOW)
U = tuple(map(output_limit, VARIABLE))
V = tuple(v for _, _, v in reference.signed_limits())
COST_U = tuple(2*u*(S//q) for q, u in zip(VARIABLE, U, strict=True))
COST_V = tuple(v*(T//q) for q, v in zip(FIXED, V, strict=True))
# Strict upper bounds on the radius numerator and the combined level charge.
ORIGINAL = (10_801_058/MU-GUARD)*S*T/(HIGH+1)
CORRELATED = (10_801_058-MU*GUARD)*S*LOW/((LOW+1)*3)
LEVEL = (32_619-M*GUARD)*T*S


def dot(values, costs):
    return sum(k*w for k, w in zip(values, costs, strict=True))


def domains(cap):
    """All possible positive magnitudes. Both -1 and 2 are squares."""
    def eligible(q, base, cap):
        assert q % 8 == 1 and q % ORDER == 1
        options = tuple(k for k in range(1, cap+1) if legendre(k*base, q) == 1)
        assert all((pow(k*base, q//2, q) == 1) == (k in options) for k in range(1, cap+1))
        return options

    variables = [eligible(q, S//q, int(cap/w)) for q, w in zip(VARIABLE, COST_U, strict=True)]
    fixed = []
    for q in FIXED:
        # The absolute coefficient bound from the 15-bit projection.
        unit = MU*(1 << 48)/(M*q)
        assert 12*unit+1 < 1 << 30 < 13*unit-1
        fixed.append(eligible(q, S*(T//q), 12))
    return variables, fixed


def compatible(left, right, cap):
    radius = dot(left, COST_U)
    return radius < cap and M*radius*(HIGH+1)+S*dot(right, COST_V) < LEVEL


def pairs(inputs, outputs, choices, doubled):
    """Generate the same pair list by field gaps and by modular division."""
    links = []
    ratios = ((1, 1), (1, 2), (2, 1)) if doubled else ((1, 1),)
    for row, modulus in enumerate(outputs):
        gaps = [abs(q-modulus)//ORDER for q in inputs]
        assert 3*max(gaps)*max(map(max, choices)) < modulus
        inverses = [pow(q, -1, modulus) for q in inputs]
        for i, j in combinations(range(len(inputs)), 2):
            for x, y in product(choices[i], choices[j]):
                left, right = x*gaps[j], y*gaps[i]
                same = any(a*left == b*right for a, b in ratios)
                u, v = center(x*inverses[i], modulus), center(y*inverses[j], modulus)
                direct = abs(u) == abs(v)
                if doubled:
                    direct |= abs(center(2*u, modulus)) == abs(v)
                    direct |= abs(center(2*v, modulus)) == abs(u)
                assert same == direct
                if same:
                    links.append((row, i, j, x, y))
    return links


def assignments(options, links, allowed):
    """Extend disjoint row matchings, filling unconstrained columns at minimum cost."""
    smallest = tuple(map(min, options))
    feasible = {}

    def extend(start, taken, values, score):
        complete = tuple(x or y for x, y in zip(values, smallest, strict=True))
        feasible[complete] = max(score, feasible.get(complete, 0))
        for index in range(start, len(links)):
            row, i, j, x, y = links[index]
            mask = ((1 << i) | (1 << j)) << (row*len(values))
            if mask & taken or values[i] not in (0, x) or values[j] not in (0, y):
                continue
            changed = list(values)
            changed[i], changed[j] = x, y
            trial = tuple(a or b for a, b in zip(changed, smallest, strict=True))
            if allowed(trial):
                extend(index+1, taken | mask, changed, score+1)

    extend(0, 0, [0]*len(options), 0)
    return feasible


@cache
def largest_matching(edges):
    if not edges:
        return 0
    first = edges[0]
    remaining = tuple(pair for pair in edges if not pair & first)
    return max(largest_matching(edges[1:]), 1+largest_matching(remaining))


def check_columns(options, outputs, links, allowed):
    """Enumerate column values, independently choosing a matching in each row."""
    columns = [{min(col)} for col in options]
    rows = [[] for _ in outputs]
    for row, i, j, x, y in links:
        trial = list(map(min, options))
        trial[i], trial[j] = x, y
        if allowed(trial):
            columns[i].add(x)
            columns[j].add(y)
            rows[row].append((i, j, x, y))

    best = None
    count = 0
    for values in product(*columns):
        if not allowed(values):
            continue
        count += 1
        score = 0
        for row in rows:
            edges = tuple((1 << i) | (1 << j) for i, j, x, y in row
                          if values[i] == x and values[j] == y)
            score += largest_matching(edges)
        trial = -score, sum(values), values
        if best is None or trial < best:
            best = trial
    return -best[0], best[2], count


def optimize(doubled, cap=ORIGINAL, *, audit=False):
    variable, fixed = domains(cap)
    least_u, least_v = tuple(map(min, variable)), tuple(map(min, fixed))
    first = pairs(VARIABLE, FIXED, variable, doubled)
    last = pairs(FIXED, VARIABLE, fixed, doubled)
    left = assignments(variable, first, lambda u: compatible(u, least_v, cap))
    right = assignments(fixed, last, lambda v: compatible(least_u, v, cap))
    best = min((-a-b, sum(u)+sum(v), u, v) for u, a in left.items() for v, b in right.items()
               if compatible(u, v, cap))
    _, _, u, v = best
    alone = min(left, key=lambda k: (-left[k], sum(k), k))
    print("Allow doubles, possible edges, feasible completions", doubled,
          len(first), len(last), len(left), len(right))
    print("Separate maxima, joint result, first only", max(left.values()), max(right.values()),
          left[u], right[v], u, v, alone)
    if audit:
        a, first_best, n = check_columns(variable, FIXED, first,
                                         lambda x: compatible(x, least_v, cap))
        b, last_best, m = check_columns(fixed, VARIABLE, last,
                                        lambda y: compatible(least_u, y, cap))
        assert a == left[u] == max(left.values()) and b == right[v] == max(right.values())
        assert first_best == u == alone and last_best == v
        print("Independent feasible column tuples", n, m)
    return (alone, least_v), (u, v), (left[u], right[v])


def ranges(u, v, cap=ORIGINAL):
    """Certify the entire original radix interval, independent of the four samples."""
    rho = sum(F(2*x*w, q) for x, w, q in zip(u, U, VARIABLE, strict=True))
    lift = GUARD+rho*(HIGH+1)/T
    tail = sum(F(y*w, q) for y, w, q in zip(v, V, FIXED, strict=True))
    height = MU*lift if cap == ORIGINAL else MU*GUARD+3*rho*(LOW+1)/LOW
    alpha, h = int(M*lift+tail), int(height)+2
    assert compatible(u, v, cap) and alpha <= 32_618 and h <= 10_801_059
    assert lift < 1 and max(2*max(U), 2*max(V)) < LIMIT
    weight = max(MU*y*(1 << 48)/(M*q)+1 for y, q in zip(v, FIXED, strict=True))
    low = sum(V)*weight+(1 << 48)
    assert weight < 1 << 30 and weight+max(V) < LIMIT
    assert low < 2**63 and M*(1 << 31)+low/(1 << 16) < 2**63
    assert M*(MU/M+1)+h < LIMIT
    assert F(sum(V), 1 << 49)+F(M, 1 << 33)+MU/(LOW-1) < F(4, 65536)
    assert max(*U, *V, h, M)+max(FIXED)//2 < LIMIT
    assert sum(U) < R and sum(V)+M+2*h < R
    print("Radius, lift, alpha, h, projection weight ceiling", round(float(rho), 7),
          round(float(lift), 10), alpha, h, int(weight)+1)


def rescale(radix, u, v):
    """Rebuild all eleven field scales, the recovery matrix and the output rows."""
    p = reference.plan(radix)
    p.parts = [2*k*(S//q) for q, k in zip(VARIABLE, u, strict=True)]
    p.k = list(v)
    p.cofactors = [k*((q-1)//M)*(T//q) for q, k in zip(FIXED, v, strict=True)]
    for i, (q, _, target, _) in enumerate(p.fields):
        denominator = p.parts[i] if i < 5 else S*p.cofactors[i-5]
        square = R*target*pow((N//8)*denominator, -1, q) % q
        root = int(fmpz(square).sqrtmod(q))
        scale = min(root, q-root)
        assert scale and ((N//8)*scale**2*denominator-R*target) % q == 0
        p.fields[i] = q, denominator, target, scale
    p.matrix = [[center(R**2*part*pow(S*f, -1, q), q) for part in p.parts]
                for q, f in zip(FIXED, p.cofactors, strict=True)]
    return p


def verify_matches(p, target):
    def count(rows):
        return sum(sum(row.count(x)//2 for x in set(row)) for row in rows)

    for a in (1, 3):
        outputs = [p.output_weights(a, i)[:6] for i in range(5)]
        assert (count(p.matrix), count(outputs)) == target


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the arithmetic checks")
    for bound in (ORIGINAL, CORRELATED):
        print("Radius limit", float(bound/S))
        solo, joint, target = optimize(False, bound, audit=True)
        optimize(True, bound, audit=True)
        for scales in (solo, joint):
            ranges(*scales, bound)
        verify_matches(rescale(min(reference.RADICES), *joint), target)
