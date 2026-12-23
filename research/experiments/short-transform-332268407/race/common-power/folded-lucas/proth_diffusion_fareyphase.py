"""Orient the determinant-58 divisor pairs by two low bits and count by cyclic classes."""

from collections import Counter
from math import gcd
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareypool import FIRST, LIMIT, SIZE, U, forms, labels
from proth_diffusion_fareywhole import lift, pairs, shortest


def valuation(value):
    assert value
    return (value & -value).bit_length()-1


def row(S, d):
    """Use independent lattice reduction, then put the two types in one notation."""
    p, a, kind = shortest(S, d)
    if kind == 1:
        g, b, c = 1, abs(p), abs(a)
    else:
        g, b, c = 29, abs(a), abs(p)//2
    assert g*b*b+(58//g)*c*c == d and gcd(b, c) == 1
    sign = 1 if (g*b*S+c) % d == 0 else -1
    assert (g*b*S+sign*c) % d == 0
    return g, b, c, sign


def select(b, c, sign):
    """First two digits of the odd part of sign*c/(g*b), with g = 1 mod 4."""
    return sign*b*(c >> valuation(c)) % 4 == 1


def add(x, y, mod):
    return (x+y)*pow(1-58*x*y, -1, mod) % mod


def logarithm(value, u):
    """Recover the exponent of the generator 1 one bit at a time."""
    mod = 1 << u
    step, result = 1, 0
    for j in range(u):
        if value >> j & 1:
            value = add(value, -step, mod)
            result |= 1 << j
        step = add(step, step, mod)
    assert value == 0 and step == 0
    return result


def test_label(u, s, stats):
    S = s << u
    n = 1+58*S*S
    mod = 1 << u
    logs = {1: 0}
    raw = Counter()
    unitary = Counter()
    selected = []
    for d in pairs(S):
        if d == 1:
            continue
        g, b, c, sign = row(S, d)
        z = sign*c*pow(g*b, -1, mod) % mod
        logs[d] = logarithm(z, u)
        if d == n:
            assert z == 0 and (g, b, c, sign) == (1, 1, S, -1)
            continue
        w = 58//g
        t = valuation(c)
        q = (g*b*S+sign*c)//d
        r, rem = divmod(w*c*S-sign*b, d)
        mate = n//d
        assert not rem and q > 0 and r > 0
        assert (g, r, q, sign) == row(S, mate)
        assert g*r*r+w*q*q == mate
        assert b*q+c*r == S and w*c*q-g*b*r == sign
        assert valuation(q) == t == valuation(z) and c*q < 2*S and t <= u-2
        assert select(b, c, sign) != select(r, q, sign)
        residue = 1 if t == 0 else 3 << t
        assert select(b, c, sign) == (logs[d] % (4 << t) == residue)
        assert (t == 0) == (d % 4 == 3)
        point = (g*b*r+w*c*q, abs(b*q-c*r))
        assert point == lift(S, d) and valuation(point[1]) == t+1
        stats["ordered"] += 1
        if select(b, c, sign):
            selected.append(min(d, mate))
            raw[t] += 1
            if gcd(d, mate) == 1:
                unitary[t] += 1
    assert sorted(selected) == sorted(d for d in logs if 1 < d and d*d < n)
    assert sum(raw.values())+1 == len(logs)//2
    assert (1+sum(unitary.values())) % 2 == fmpz(n).is_prime()
    for a in logs:
        for b in logs:
            if a*b in logs:
                assert (logs[a]+logs[b]) % mod == logs[a*b]
                stats["products"] += 1
    powers = [int(p)**int(e) for p, e in fmpz(n).factor()]
    if len(powers) < 2:
        return
    vals = [valuation(logs[d]) for d in powers]
    mass = sum(1 << v for v in vals)
    assert unitary[0] % 2 == (len(vals) == 2 and max(vals) == 0)
    for t in range(u-1):
        period = 1 << (t+2)
        # Keep a sparse polynomial in the cyclic group. The width may be large.
        parity = {0}
        for d in powers:
            parity ^= {(v+logs[d]) % period for v in parity}
        exponent = 1 if t == 0 else -(1 << t) % period
        assert (exponent in parity) == (unitary[t] % 2)
        assert (-exponent % period in parity) == (exponent in parity)
        stats["layers"] += 1
        if max(vals) > t or mass >= period:
            assert unitary[t] % 2 == 0
            stats["forced"] += 1
        if unitary[t] % 2:
            stats["odd"] += 1


def target():
    lower = upper = count = 0
    for d, k, c in forms(LIMIT):
        # k = g*b, with g = 1 mod 4.
        pos, neg = labels(d, k, c, U, FIRST)
        assert select(k, c, 1) != select(k, c, -1)
        for i, sign in ((pos, -1), (neg, 1)):
            m = (SIZE-1-i)//d+1
            if select(k, c, sign):
                lower += m
            else:
                upper += m
        count += 1
    assert lower+upper == 98_856_231
    print("Target opposite pairs, selected small and selected complementary incidences",
          count, lower, upper)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    stats = Counter()
    for u in (12, 17, 22, 27):
        for i in range(96):
            test_label(u, 6*i+1, stats)
    test_label(39, 1, stats)
    print("Labels and counts", 385, dict(stats))
    target()
    print("CPU seconds", round(process_time()-start, 4))
