"""Exact range and short structural checks for general resident products."""

from fractions import Fraction as F
from math import prod
from random import Random

import gfn_family_four_sign_refresh as refresh


N = 1 << 21
STATES = (1 << 20)+683
FIELDS = (1053818881, 1056440321, 1074266113, 1083703297, 1085276161, 1091043329,
          1092616193, 1095761921, 1099431937, 1102053377, 1103626241)


def bounds():
    u, v = prod(FIELDS[:5]), prod(FIELDS[5:])
    radius = 2*1087000**8
    assert 1024*(radius+2) < v and 1000*3*u < 995*v
    assert min(FIELDS) > 2*N
    rows = ((F(29, 1000), 3834, F(56733, 1000), F(2, 10**11)),
            (F(408, 10000), 5413, F(111391, 1000), F(256, 10**37)))
    k = F(1733, 1000)
    assert k*k > 3
    for t, width, cap, budget in rows:
        tilt = 1+t*k/2
        g = t*t/(8*(1-3*t*t/16))+4*k*t*(tilt/65536)**2/(1-t*k/4)
        assert 2*N*(tilt-1)/65536+N*g/4 < cap
        risk = 4*N*STATES/refresh.series(t*width-cap, 256)
        assert risk < budget
        print("Independent width, upper probability", width, f"{float(risk):.12g}")
    refresh.main()
    bound = F(1988573, 10**17)
    spare = int((F(2, 10**11)/bound-1)*STATES)
    assert spare == 6029 and bound*(STATES+spare)/STATES < F(2, 10**11)
    print("Additional aligned products per sign", spare)


def convolution(a, b):
    n = len(a)
    out = [0]*n
    for i, x in enumerate(a):
        for h, y in enumerate(b):
            out[(i+h) % n] += x*y if i+h < n else -x*y
    return out


def action(a, c, d):
    n = len(a)
    multiplier = [0]*n
    multiplier[0], multiplier[n//4], multiplier[3*n//4] = c, d, -d
    return convolution(a, multiplier)


def check_groups(a, b, c, d, direct):
    n = len(a)
    j = n//4
    for target in range(n):
        left, right = set(), set()
        same, forward, reverse = 0, 0, 0
        for group in range(j):
            partner = (target-group) % j
            edges = set()
            total = 0
            for shift, coeff in ((0, c), (j, d), (3*j, -d)):
                for i in range(group, n, j):
                    h = (target-shift-i) % n
                    assert h % j == partner
                    edges.add((i, h))
                    sign = (-1)**((i+h+shift)//n)
                    total += sign*coeff*a[i]*b[h]
            assert len(edges) == 12
            if group == partner:
                same += total
            elif group < partner:
                forward += total
                left.update((group, partner))
            else:
                reverse += total
                right.update((group, partner))
        assert left == right and j-len(left) <= 2
        assert same+forward+reverse == direct[target]


def small():
    rng = Random(2026122397)
    count = 0
    for n in (8, 16, 32, 64):
        for sign in (-1, 1):
            for equal in (False, True):
                a = [rng.randrange(-31, 32) for _ in range(n)]
                b = a if equal else [rng.randrange(-31, 32) for _ in range(n)]
                left, right = action(a, 23, 7*sign), action(b, 23, 7*sign)
                raw = convolution(left, right)
                bits = convolution([x & 1 for x in left], [x & 1 for x in right])
                q = min(FIELDS)
                parity = [(x+q//2) % q-q//2 for x in bits]
                c, d = 23**2+2*7**2, 2*23*7
                for _ in range(3):
                    check_groups(a, b, c, sign*d, raw)
                    assert all((x-y) % 2 == 0 for x, y in zip(raw, parity))
                    count += n
                    c, d = 2*d-c, c-d
                    raw = action(raw, -1, sign)
                    parity = action(parity, -1, sign)
    print("Short coefficient and parity comparisons", count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable integer checks")
    bounds()
    small()
