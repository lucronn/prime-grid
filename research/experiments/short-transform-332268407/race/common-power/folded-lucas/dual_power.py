"""Two incomplete power labels in the shifted-pair screen. Small exact checks."""

from collections import Counter
from itertools import combinations, combinations_with_replacement
import json
from math import isqrt
import sys
from time import perf_counter

from power_readout import height
from shift_test import HERE, M, negative, shifted_count


def exponents(p):
    stop = [(p+1) >> (skip+1) for skip in range(1, height(p)-1)]
    return sorted({2, *stop})


def degree_check(p, degree, stats):
    """Check Newton's leading coefficient for every possible first two sums."""
    j, residue = divmod(degree, 3)
    exceptions = 0
    for a in range(p):
        for b in range(p):
            # Polynomials in the third elementary symmetric function.
            prev = [[3], [a], [(a*a-2*b) % p]]
            for n in range(3, degree+1):
                last = [0]*(1+n//3)
                for src, factor, offset in zip(reversed(prev), (a, -b, 1), (0, 0, 1)):
                    for i, value in enumerate(src):
                        last[i+offset] += factor*value
                prev = prev[1:] + [[v % p for v in last]]
            expected = (3, degree*a, degree*((j+1)*a*a*pow(2, -1, p)-b))[residue] % p
            assert prev[-1][j] == expected
            exceptions += expected == 0
    assert exceptions <= p
    stats["newton_coefficients"] += p*p


def sixth_moment(p, degree, stats):
    powers = [pow(t, degree, p) for t in range(p)]
    triples = Counter()
    for x, y, z in combinations_with_replacement(range(p), 3):
        coords = ((x+y+z) % p, (x*x+y*y+z*z) % p,
                  (powers[x]+powers[y]+powers[z]) % p)
        triples[coords] += 1 if x == z else 3 if x == y or y == z else 6
    assert sum(triples.values()) == p**3
    energy = sum(n*n for n in triples.values())
    assert energy <= (6*(degree//3)+4)*p**3
    stats["triple_energies"] += 1
    if p > 31:
        return

    # Integer coefficients of the sixth moment in the cyclic group ring.
    # Dilation of the input gives p-1 copies of each k=1 sum.
    total = [0]*p
    for k, mult in ((0, 1), (1, p-1)):
        for a in range(p):
            for b in range(p):
                hist = [0]*p
                for t in range(p):
                    hist[(k*t+a*t*t+b*powers[t]) % p] += 1
                cube = hist
                for _ in range(2):
                    nxt = [0]*p
                    for i, u in enumerate(cube):
                        for h, v in enumerate(hist):
                            nxt[(i+h) % p] += u*v
                    cube = nxt
                for i, u in enumerate(cube):
                    for h, v in enumerate(cube):
                        total[(i-h) % p] += mult*u*v
    assert len(set(total[1:])) == 1 and total[0]-total[1] == p**3*energy
    stats["exact_sixth_moments"] += 1


def small_graphs(p, stats):
    values = {a: [pow(t, a, p) for t in range(p)] for a in [1]+exponents(p)}
    for degree in exponents(p)[1:]:
        d = (p+1)//(2*degree)
        forward = Counter(zip(values[1], values[2], values[degree]))
        inverse = Counter()
        for u in range(p):
            t = pow(u, 2*d, p)
            for sign in (-1, 1):
                inverse[sign*t % p, t*t % p, u*u % p] += 1
        assert inverse == forward+forward
        stats["inverse_points"] += p
        if p <= 47:
            degree_check(p, degree, stats)
            sixth_moment(p, degree, stats)

    for a, b in combinations(values, 2):
        assert b % a == 0
        e = b//a
        f = (p+1)//(2*e)
        assert e*f == (p+1)//2 and min(e, f) >= 2
        points = list(zip(values[a][1:], values[b][1:]))
        pairs = Counter(((x+u) % p, (y+v) % p)
                        for x, y in points for u, v in points)
        energy = sum(n*n for n in pairs.values())
        assert energy <= 4*min(e, f)*(p-1)**2
        stats["pair_energies"] += 1
        if p <= 31:
            four = Counter()
            for (x, y), c in pairs.items():
                for (u, v), n in pairs.items():
                    four[(x+u) % p, (y+v) % p] += c*n
            assert p*p*sum(n*n for n in four.values()) <= 85*(p-1)**8
            stats["exact_eighth_moments"] += 1


def joint_bins(x, y, p):
    return bytearray(negative(a, p) + 2*negative(b, p) + 4*negative(a+b, p)
                     for a, b in zip(x, y))


def best_sign(labels, length, verify):
    """Evaluate every binary lookup table on three bits, modulo global negation."""
    p = len(labels)
    first = (p+1-length)//2
    twice = labels+labels
    window = [0]*8
    for v in twice[first:first+length]:
        window[v] += 1
    edges = [[0]*8 for _ in range(8)]
    for t, v in enumerate(labels):
        row = edges[v]
        for h, count in enumerate(window):
            row[h] += count
        window[twice[t+first]] -= 1
        window[twice[t+first+length]] += 1
    assert sum(map(sum, edges)) == p*length
    if verify:
        direct = Counter((v, labels[(t+s) % p]) for t, v in enumerate(labels)
                         for s in range(first, first+length))
        assert all(edges[i][j] == direct[i, j] for i in range(8) for j in range(8))
    weights = [(i, j, edges[i][j]+edges[j][i]) for i, j in combinations(range(8), 2)]
    return max((sum(n for i, j, n in weights if ((mask >> i) ^ (mask >> j)) & 1), mask)
               for mask in range(0, 256, 2))


def joint_readout(sample):
    p, length = sample["n"], sample["shifts"]
    values = {a: [pow(t, a, p) for t in range(p)] for a in exponents(p)}
    best = {"original_plus_stop": [], "two_stops": []}
    for a, b in combinations(values, 2):
        labels = joint_bins(values[a], values[b], p)
        hits, mask = best_sign(labels, length, p == 1279)
        best["original_plus_stop" if a == 2 else "two_stops"].append((hits, a, b, mask))
    summary = dict(p=p, pairs=p*length, root=sample["passes"]["root"])
    for key, rows in best.items():
        hits, a, b, mask = max(rows)
        labels = joint_bins(values[a], values[b], p)
        bits = bytearray((mask >> i) & 1 for i in labels)
        assert shifted_count(bits, length) == hits < summary["root"]
        summary[key] = dict(label_pairs=len(rows), hits=hits, exponents=[a, b], mask=mask)
    return summary


def benchmark():
    width = M+31
    floor = width-1
    assert floor == 332192838 and 2+width < 1 << 29
    # Coefficients (c, a) encode 2^c gamma^(-a), with gamma=q^32 / 512.
    # K bounds |A-A|/|A|. L bounds |A-hA|/|A|. Q=(5L)^5 <= (8L)^5.
    k = (12+2, 9+1)
    l = (2*12+5+2, 2*9+2+1)
    q = (5*(l[0]+3), 5*l[1])
    c = 4+7+12+k[0]+2*q[0]
    a = 2+9+k[1]+2*q[1]
    assert (c, a) == (377, 231)
    power, constant = 32*a, c+9*a
    # For the projection collision we need p > 2^6 (32/gamma²)^8.
    assert constant >= 6+5*8 and a >= 16
    loss = (floor-constant)//power
    assert floor >= loss+1

    def row(margin, queries):
        excess = 2*(margin-30*queries)-49
        assert excess > 0
        return dict(phase_log2_max=-margin, queries=queries, pass_excess_log2_max=-excess)

    return dict(width=width, first_skip=1, last_skip=M-2,
                original_plus_stop=row(floor//14-2, 780_000),
                any_two_labels=row(loss-1, 1_400),
                orbit_constant_bits=constant, orbit_exponent=power)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record only for initial calculation")
    start = perf_counter()
    stats = Counter()
    for p in range(7, 128, 8):
        if all(p % n for n in range(2, isqrt(p)+1)):
            small_graphs(p, stats)
    examples = json.loads((HERE/"shift_test.json").read_bytes())["result"]["examples"]
    readouts = [joint_readout(sample) for sample in examples if sample["prime"]]
    result = dict(controls=dict(stats), benchmark=benchmark(), readouts=readouts)
    elapsed = perf_counter()-start
    file = HERE/"dual_power.json"
    if sys.argv[1:]:
        with file.open("x") as out:
            json.dump(dict(result=result, seconds=elapsed), out, indent=2)
            out.write("\n")
    assert json.loads(file.read_bytes())["result"] == result
    print(stats, result["benchmark"], elapsed)
    for key in ("original_plus_stop", "two_stops"):
        rates = [row[key]["hits"]/row["pairs"] for row in readouts]
        print(key, sum(row[key]["label_pairs"] for row in readouts), min(rates), max(rates))


if __name__ == "__main__":
    main()
