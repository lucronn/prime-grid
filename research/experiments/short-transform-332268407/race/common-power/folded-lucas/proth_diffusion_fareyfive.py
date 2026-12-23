"""Pair the C=1 and C=5 corrections across different norms of the same level."""

from collections import Counter
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bridge import L


def node(P, D, y):
    x = D-y
    z, rem = divmod(P*P-x*y, D)
    assert not rem and x > 0 and x % 2 and z > y > 0 and y % 2 == z % 2 == 0
    return x, y, z


def lifted(P, a, y):
    """Both even representatives of the two pairs of roots reducing to +/-y."""
    D = 5*a
    points = []
    for base in (y, a-y):
        for w in range(base, D, a):
            if w % 2 == 0 and (w*w+P*P) % 5 == 0:
                points.append(node(P, D, w))
    assert len(set(points)) == 2
    return points


def literal(t, K, C):
    """Count the original coefficient triples on one node, using a period in s."""
    x, y, z = t
    D = x+y
    radius = isqrt(K*K*D*D-C*C*(x*y+x*z+y*z)-1)
    lo = -((radius+C*y)//D)
    hi = (radius-C*y)//D
    total = 0
    period = 16*C
    for s in range(period):
        A, rem = divmod(s*s-K*K, C)
        if rem:
            continue
        B = A+C+2*s
        if (A*x+B*y+C*z) % 32 in (1, 31):
            total += (hi-s)//period-(lo-1-s)//period
    return total


def window(P, K, a, x, drop):
    """Count both scales in a single interval of signed w, with integer multiplicity."""
    lifts = Counter((r*P+v*K*a) % 5 for r in (2, -2) for v in (1, -1))
    periods, tail = divmod(K, 80)
    first = fifth = 0
    for t in range(80):
        w = a-x+t*a
        if w*w % 32 not in (a % 32, -a % 32):
            continue
        amount = 2*periods+int(t < tail)+int(t >= 80-tail)
        if drop and t == (K-1) % 80:
            amount -= 1
        first += amount
        fifth += amount*lifts[w % 5]
    return first, fifth


def check_family(t):
    s = 1 << t
    P, K = 2*s*s, 4*s
    count = odd = 0
    for v in range(1, s//4, 2):
        x = v*v
        a, rem = divmod(P-2*s*v+x, 17)
        if rem or a % 5 == 0:
            continue
        y = a-x
        base = node(P, a, y)
        other = lifted(P, a, y)
        direct = literal(base, K, 1), sum(literal(q, K, 5) for q in other)
        drop = P*P+x*x > 2*K*a*x
        assert window(P, K, a, x, drop) == direct
        count += 1
        odd += direct[0] % 2
    print("t, triples of nodes, odd first values", t, count, odd)
    return count


def target():
    h = (L+1)//2
    t = (h-2)//3
    assert t == 27_682_733 and t % 8 == 5 and h == 3*t+2
    # For t>=5, powers modulo 2720 have period 8.
    s = pow(2, t, 2720)
    P, K = 2*s*s, 4*s
    upper = pow(2, t-2, 2720)
    # All inequalities below use only the symbolic bound s>=2^16 for the true s.
    eligible = full_odd = marked = full_parity_count = 0
    residues = []
    for v in range(1, 1360, 2):
        x = v*v
        a, rem = divmod(P-2*s*v+x, 17)
        if rem or a % 5 == 0:
            continue
        eligible += 1
        first, fifth = window(P, K, a, x, False)
        assert first % 2 == 0
        ones = fifth % 2
        full_odd += ones
        full_parity_count += ones*((upper+1359-v)//1360 % 2)
        bounded = window(P, K, a, x, True)
        assert (first-bounded[0]) == (fifth-bounded[1])
        if first != bounded[0]:
            residues.append(v)
            marked += 1
    print("Eligible, full fifth odd, boundary residues, odd repetitions", eligible, full_odd,
          marked, full_parity_count)
    assert (eligible, full_odd, marked, full_parity_count) == (48, 20, 12, 10)
    print("Boundary residues mod 1360", residues)
    # The paired answer above does not need the root. Certify both sides separately.
    rad = fmpz(17) << (t+4)
    q = rad.isqrt()
    assert q*q < rad < (q+1)**2
    assert int(q % 21760) == 8552
    endpoint = (int(q % 21760)//8+2) % 2720
    odd = sum((endpoint+1360-v)//1360 % 2 for v in residues)
    assert endpoint == 1071 and odd == 9
    print("Endpoint mod 2720, odd drops, individual parities, joined",
          endpoint, odd, odd % 2, (odd+full_parity_count) % 2, full_parity_count % 2)


def positive_fraction():
    """Classes that pair in every admissible root, including the canonical sign."""
    minimum = 200
    for a in (1, 9, 17, 25):
        D = next(n for n in range(a, 160, 32) if n % 5 == 1)
        for y in range(0, 160, 2):
            count = sum((y+s*D)**2 % 32 == a and (y+s*D) % 5 != 0 for s in range(-63, 63))
            minimum = min(minimum, count)
    print("Minimum pairs per base node in the positive fraction construction", minimum)
    assert minimum >= 10


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert sum(check_family(t) for t in range(11, 17)) > 0
    target()
    positive_fraction()
    print("CPU seconds", round(process_time()-start, 4))
