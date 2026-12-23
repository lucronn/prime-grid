"""Projective coordinates for all convergents and a joint collision test for two phases."""
from itertools import combinations
import json
from math import gcd, isqrt
from pathlib import Path
import sys

from period import check

HERE = Path(__file__).resolve().parent


def ray(index, x, n):
    j, phase = divmod(index, 3)
    if phase == 0:
        return 2*(j+1)-x, 2
    if phase == 2:
        return j+1, 1
    denominator = ((2*pow(3, j, n)-1)*(2*x-1)+1) % n
    return ((j+1)*denominator-1) % n, denominator


def determinant(left, right):
    return left[0]*right[1]-left[1]*right[0]


def controls():
    pairs = fixed = factors = poles = 0
    for length in range(1, 13):
        for u in (1, 5, 7, 13, 25, 35, 49, 55, 121, 289):
            x = 3**length*u
            n = x*x-x+1
            p, q = x-1, 1
            a, b, h, t = 1, 0, 0, 1
            points = []
            for i in range(1+3*length):
                digit = (isqrt(n)+p)//q
                a, b, h, t = a*digit+b, a, h*digit+t, h
                p = digit*q-p
                q = (n-p*p)//q
                points.append((a, h))
                # Remove the initial digit and apply the common projective change.
                v = h
                w = a-2*(x-1)*h
                normalized = ((2*x-1)*v, 2*((x-1)*v+w))
                candidate = ray(i, x, n)
                check(gcd(*candidate, n) == 1, "invalid column")
                check(determinant(normalized, candidate) % n == 0, "changed ray")
                poles += gcd(candidate[1], n) > 1
            for i, j in combinations(range(len(points)), 2):
                exact = gcd(determinant(points[i], points[j]), n)
                predicted = gcd(determinant(ray(i, x, n), ray(j, x, n)), n)
                check(exact == predicted, "determinant gcd")
                pairs += 1
                if i % 3 == 1 or j % 3 == 1:
                    continue
                fixed += 1
                factors += 1 < exact < n
                if i % 3 == j % 3:
                    check((j//3-i//3) % exact == 0, "same-phase collision")
                else:
                    j0, j2 = (i//3, j//3) if i % 3 == 0 else (j//3, i//3)
                    short = 4*(j0-j2)-1
                    check((short**2+3) % exact == 0, "root missing")
    check(factors > 0, "trivial checks only")
    return dict(pairs=pairs, two_phase_pairs=fixed, proper_factors=factors, poles=poles)


def target():
    direct = json.loads((HERE/"roots.json").read_bytes())
    replay = json.loads((HERE/"roots_verify.json").read_bytes())
    check(direct["sha256"] == replay["sha256"] and not direct["hits"] and not replay["hits"],
          "root replay mismatch")
    check(direct["max_root"] == replay["t_max"], "root range")
    tested = 0
    total = 0
    for key, count in direct["lengths"].items():
        length = int(key)
        check(4*length+3 <= direct["max_root"] and length < direct["bound"], "range")
        tested += count*length*(2*length+1)
        total += count*3*length*(3*length+1)//2
    return dict(candidates=sum(direct["lengths"].values()), two_phase_pairs=tested,
                total_pairs=total, remaining_pairs=total-tested)


if __name__ == "__main__":
    report = dict(controls=controls(), target=target())
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    check(report == json.loads(path.read_bytes()), "record changed")
    print(report)
