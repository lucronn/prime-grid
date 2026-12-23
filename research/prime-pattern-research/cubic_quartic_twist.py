"""Finite trace selector, cubic twists and direct polynomial checks."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import comb, prod

from character import jacobi
from cubic_lift import fields
from cubic_pivot import conj
from cubic_quartic import normalized
from cubic_resolvent import product_eis, split_root
from dyadic import N_BITS
from structure import primes_through


def choose(z, k):
    result = Q(1)
    for i in range(k):
        result *= (z-i)/(i+1)
    return result


def series():
    h = [Q(1)]
    for j in range(1, 33):
        coefficient = choose(j+Q(1, 2), 4*j)/(2*j+1)
        assert coefficient == choose(-2*j-Q(1, 2), j-1)/(2*j*64**j)
        h.append(coefficient)
    powers = [[Q(1)]+[Q(0)]*32]
    for _ in range(6):
        row = powers[-1]
        powers.append([sum(row[i]*h[j-i] for i in range(j+1)) for j in range(33)])
    assert [64*(a-b) for a, b in zip(powers[6], powers[4])] == [0, 1]+[0]*31
    print("verified formal identity through", len(h)-1)


def parameter_grid(p, counts):
    fibres = defaultdict(list)
    for v in range(p):
        fibres[64*v*v*(v-1) % p].append(v)
    good = {c: vs for c, vs in fibres.items() if len(vs) == 3}
    assert len(good) == (p-7)//6
    by_ratio = Counter()
    states = {}
    for r in range(p):
        d = (r*r+r+1) % p
        if not d or r in (0, p-1, 1, p-2, (p-1)//2):
            continue
        vs = [a*pow(d, -1, p) % p for a in (r*(r+1), r+1, -r)]
        c = -64*r*r*(r+1)**2*pow(d, -3, p) % p
        assert sorted(vs) == good[c]
        equal = jacobi(r, p) == jacobi(-1-r, p) == 1
        assert equal == (len({jacobi(v, p) for v in vs}) == 1)
        by_ratio[c] += 1
        if c in states:
            assert states[c] == equal
            continue
        states[c] = equal
        h = normalized(c, (p+1)//2, p)*pow(4, -1, p) % p
        signed = jacobi(c, p)*h % p
        if equal:
            assert signed == 1
        else:
            signs = [jacobi(v, p) for v in vs]
            target = vs[signs.index(-sum(signs))]
            assert signed == (2*target-1) % p
        counts["formal equation holds on truncation"] += (64*h**4*(h*h-1)-c) % p == 0
        counts["equal" if equal else "mixed"] += 1
    assert set(by_ratio) == set(good) and all(v == 6 for v in by_ratio.values())
    assert sum(states.values()) == (p-7)//24
    return states


def folded_section(section, x, p):
    middle = len(section)//2
    prev, current = 2, (x+2) % p
    result = section[middle]
    for j in range(1, middle+1):
        result += (-1)**j*section[middle+j]*current
        prev, current = current, ((x+2)*current-prev) % p
    return (-1)**middle*result % p


def quarter_sum(c, p):
    exponent = (p-3)//4
    ratio = -c*pow(64, -1, p) % p
    return sum(exponent*pow(exponent-j, -1, p)*comb(exponent-j, 2*j)*pow(ratio, j, p)
               for j in range(exponent//3+1)) % p


def sections(p, states, counts):
    q = (p-1)//6
    section = [comb(3*q-1, 3*j+1) % p for j in range(q)]
    assert all(section) and section == section[::-1]
    oriented = {}
    for z in range(1, p):
        t = pow(z, 3, p)
        if t in (1, p-1) or t in oriented:
            continue
        c = (t+pow(t, -1, p)-2)*64*pow(27, -1, p) % p
        assert c in states
        reference = jacobi(c, p)*normalized(c, 3*q+1, p)*pow(4, -1, p) % p
        orbit = [z*pow(split_root(p), j, p) % p for j in range(3)]
        first = sum(pow(1+a+a*a, 3*q+1, p)*pow(3*a, -1, p) for a in orbit)
        residual = sum(u*pow(-t, j, p) for j, u in enumerate(section)) % p
        second = -(t-1)*jacobi(t-1, p)*residual
        assert reference == first % p == second % p
        x = 27*c*pow(64, -1, p) % p
        folded = folded_section(section, x, p)
        assert pow(t, (q-1)//2, p)*folded % p == residual
        square = -x*jacobi(c, p)*folded**2 % p
        assert square == reference**2 % p == ((t-1)*residual)**2 % p
        value = quarter_sum(c, p)
        assert (3*folded+2*pow(-3, (p-3)//4, p)*value) % p == 0
        assert (c*jacobi(c, p)*value*value-16*square) % p == 0
        if value:
            signed_root = 4*reference*pow(value, -1, p) % p
            assert (signed_root**2-c*jacobi(c, p)) % p == 0
            counts["signed roots"] += 1
        else:
            assert (c+8) % p == 0
            counts["zero scalar"] += 1
        assert (square == 1) == states[c]
        if square != 1:
            assert (c*pow(8*(square-1), -1, p)-1) % p == reference
        oriented[t] = reference
        counts["oriented sections"] += 1
    assert len(oriented) == 2*q-2
    assert all(oriented[pow(t, -1, p)] == v for t, v in oriented.items())


def interpolation(p, states, counts):
    if not states:
        return
    q = (p-1)//6
    xs = {27*c*pow(64, -1, p) % p: c for c in states}
    assert len(xs) == q-1
    polynomial = [1]
    for x in xs:
        polynomial = [(a-x*b) % p for a, b in zip([0]+polynomial, polynomial+[0])]
    assert polynomial == [comb(q+j, 2*j+1) % p for j in range(q)]
    leading = 0
    for x, c in xs.items():
        derivative = prod(x-y for y in xs if y != x)
        leading += normalized(c, (p+1)//2, p)*pow(4*derivative, -1, p)
    scale = (3*q+1)*pow(64*pow(27, -1, p), q, p)
    assert (1024*leading+2027*scale) % p == 0 and leading % p
    counts["interpolation grids"] += 1


def rotations():
    selected = []
    for i in range(64):
        b = (1+i, 2*i)
        for j in selected:
            unit = product_eis(b, conj((1+j, 2*j)))
            cube = product_eis(product_eis(unit, unit), unit)
            # (unit/conjugate(unit))^6 = 1 iff unit^3 is real or purely imaginary.
            if cube[1] == 0 or 2*cube[0] == cube[1]:
                break
        else:
            selected.append(i)
        if len(selected) == 8:
            break
    assert len(selected) == 8
    print("rotations", selected)
    return selected


def twists(p, states, choices, counts):
    w = split_root(p)
    s = (1+2*w) % p
    for m, x, y, labels in fields():
        if m*x*y % p and labels[p % m] == 0:
            break
    else:
        counts["no field"] += 1
        return
    z = (x+y*s)*pow(x-y*s, -1, p) % p
    v = next(a for a in range(1, p) if pow(a, 3, p) == z)
    ratios = {(1+t*s)*pow(1-t*s, -1, p) % p for t in range(p)
              if (1+3*t*t) % p}
    assert ratios == set(range(1, p-1))
    ratios.add(p-1)
    by_c = Counter()
    signs = {}
    for b in ratios:
        q = v*b % p
        arg = z*pow(b, 3, p) % p
        c = -64*(2+arg+pow(arg, -1, p))*pow(27, -1, p) % p
        if arg in (1, p-1):
            counts["degenerate twists"] += 1
            signs[b] = False
            continue
        by_c[c] += 1
        row = [jacobi(1+q*pow(w, j, p), p) for j in range(3)]
        signs[b] = len(set(row)) == 1
        assert states[c] == signs[b]
        if not signs[b]:
            u = q*pow(w, row.index(-sum(row)), p) % p
            out = (u+pow(u, -1, p)) % p
            assert (out**3-3*out-arg-pow(arg, -1, p)) % p == 0
            original = u*pow(b, -1, p) % p
            assert original**3 % p == z
            counts["untwisted"] += 1
    assert set(by_c) == set(states) and all(n == 6 for n in by_c.values())
    assert sum(signs.values()) == (p-7)//4
    if any((1+3*i*i) % p == 0 for i in choices):
        counts["nonunit rotation"] += 1
        return
    rot = [(1+i*s)*pow(1-i*s, -1, p) % p for i in choices]
    if any((a**6-b**6) % p == 0 for a, b in combinations(rot, 2)):
        counts["rotation collision"] += 1
        return
    for length in range(1, 9):
        misses = sum(all(signs[b*r % p] for r in rot[:length]) for b in ratios)
        excess = 4**length*misses-p
        assert excess <= 0 or excess**2 <= ((4**length-1)*(2*length-1))**2*p
        counts["joint checks"] += 1
        if length == 8:
            counts["eight misses"] += misses
            counts["eight starts"] += p-1


def budgets():
    # Accuracy above the fixed 3/4 mixed guess using adaptive bounded-degree sign tests.
    # At b bits there are at most 2^b paths. Bound the sum by the triangle inequality.
    for products in (0, 256, 1_000_000):
        bits = (N_BITS-1)//2-products-200
        assert bits > 0 and 12*bits+10 < 2**32
        assert bits+products+33+128 < (N_BITS-1)//2
        print("products, adaptive binary bits with advantage below 2^-128", products, bits)
    print("normalized products and ordinary products", 4*(N_BITS-1), 6*N_BITS)
    assert all(2027 % p for p in primes_through(45)) and 2027 % 24 != 7


if __name__ == "__main__":
    series()
    choices = rotations()
    counts = Counter()
    for p in primes_through(511):
        if p % 24 == 7:
            states = parameter_grid(p, counts)
            interpolation(p, states, counts)
            sections(p, states, counts)
            twists(p, states, choices, counts)
            counts["primes"] += 1
    print("grid", dict(counts))
    budgets()
