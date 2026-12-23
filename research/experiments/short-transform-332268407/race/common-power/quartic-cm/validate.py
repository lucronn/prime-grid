"""Check the projective group law against affine operations and independent primality results."""
from collections import Counter
import json
from pathlib import Path
import sys

from flint import fmpz
from criterion import (INF, addition_polynomial, common_powers, double, inputs,
                       require, short_multiple, test, translate)

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "plus-cm"))
from check import add, multiply


def x_coordinate(point, scale=1):
    return INF if point is None else (point[0], scale)


def equal(left, right, p):
    x, z = left
    u, v = right
    return (x % p != 0 or z % p != 0) and (x*v-u*z) % p == 0


def local_checks():
    counts = Counter()
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43):
        nonsquare = next(a for a in range(2, p) if pow(a, (p-1)//2, p) == p-1)
        for scale in (1, nonsquare):
            # On y²=x³+scale³ the normalized abscissa x/scale follows the same law.
            points = [None] + [(x, y) for x in range(p) for y in range(p)
                               if (y*y-x**3-scale**3) % p == 0]
            for left in points:
                u = x_coordinate(left, scale)
                require(equal(double(u, p), x_coordinate(add(left, left, p), scale), p),
                        "doubling")
                counts["doublings"] += 1
                for k in (1, 2, 3, 4, p, 65, 65**2, 455**2):
                    expected = x_coordinate(multiply(k, left, p), scale)
                    require(equal(short_multiple(k, u, p), expected, p), "ladder")
                    counts["ladder"] += 1
                for right in points:
                    v = x_coordinate(right, scale)
                    a, b, s = addition_polynomial(u, v, p)
                    require((a, b, s) != (0, 0, 0), "zero polynomial")
                    opposite = None if right is None else (right[0], -right[1] % p)
                    x, z = x_coordinate(add(left, right, p), scale)
                    y, w = x_coordinate(add(left, opposite, p), scale)
                    # Compare coefficients, including repeated roots and infinity.
                    h, m, t = z*w, x*w+y*z, x*y
                    require((a*m-b*h) % p == (a*t-s*h) % p == (b*t-s*m) % p == 0,
                            "quadratic")
                    counts["point_pairs"] += 1
    return dict(counts)


def affine_prime(k, j, p):
    d = 2**k
    c = 1 + (390*j+65)*d
    w = c*c * pow(2*d*d, -1, p) % p
    require((w*w+w+1) % p == 0, "orientation")
    signs = [pow(z, (p-1)//2, p) for z in (5, 4+w, 4+w*w)]
    require(signs == [p-1, 1, p-1], "halving")
    point = (4, int(fmpz(65).sqrtmod(p)))
    torsion = (-w % p, 0)
    image = (4*w % p, point[1])
    left = multiply((c*c-1)//2, point, p)
    right = multiply(d*d, image, p)
    require(left == add(right, torsion, p), "signed affine endpoint")
    v, b, q = common_powers(k, p)
    for x, scalar in [(v, d), (b, d*d//2), (q, d*d)]:
        require(equal(x, x_coordinate(multiply(scalar, point, p)), p), "chain")
    require(equal(translate(q, c, d, p), x_coordinate(left), p), "translation")


def compare():
    initial = json.loads((HERE / "criterion.json").read_bytes())
    known = [(r["k"], j) for r in initial for j in r["hits"]]
    for k, j in known:
        affine_prime(k, j, inputs(k, j)[3])
    counts = Counter()
    hits = []
    for k in (108, 120, 132):
        for j in range(300, 556):
            n = ((1+(390*j+65)*2**k)**2 + 4**k)**2 + 3*16**k
            require(inputs(k, j)[3] == n, "input formula")
            status = test(k, j)
            proven = bool(fmpz(n).is_prime())
            require((status == "prime") == proven, f"mismatch for {k}, {j}")
            counts[status] += 1
            if proven:
                hits.append([k, j])
                affine_prime(k, j, n)
    return dict(held_out=dict(counts), new_primes=hits, signed_checks=len(known)+len(hits))


if __name__ == "__main__":
    report = dict(projective=local_checks(), controls=compare())
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    require(report == json.loads(path.read_bytes()), "validation record changed")
    print(report)
