"""Replay the small-denominator directions in the record theta count."""
from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz, nmod_mat

from grid_record_axis import PAIR, count
from grid_record_linear import RECORD, S, SIZE

MOD = 1_000_000_007


def signed(bound):
    root = isqrt(bound)
    return range(-root, root+1)


def ternary(n):
    for z in signed(n//3):
        residual = n-3*z*z
        for x in signed(residual):
            y = isqrt(residual-x*x)
            if y*y == residual-x*x:
                yield x, y, z
                if y:
                    yield x, -y, z


def quaternary(n):
    """Enumerate all signed solutions, joining two independent pair tables."""
    pairs = defaultdict(list)
    for x in signed(n):
        for y in signed(n-x*x):
            pairs[x*x+y*y].append((x, y))
    for w in signed(n//3):
        residual = n-3*w*w
        for z in signed(residual):
            for x, y in pairs.get(residual-z*z, ()):
                yield x, y, z, w


def line(v, p):
    inverse = pow(next(x for x in v if x % p), -1, p)
    return tuple(x*inverse % p for x in v)


def baseline(h, b, triples):
    """Shell count when h and N are coprime."""
    result = 6*h*sum(gcd(h, *y) == 1 for y in triples)
    if h % 3 == 0:
        result *= 2
    for q, _ in fmpz(h).factor():
        q = int(q)
        if q > 3:
            chi = pow(-3*b, (q-1)//2, q)
            if chi == q-1:
                chi = -1
            result = result//q * (q-chi)
    return result


def corrected(h, b, n, triples):
    return sum((d if d % 12 in (1, 11) else -d)*baseline(h//d, b, triples)
               for d in range(1, h+1) if h % d == n % d == 0)


def restricted(n, t, h, coefficients, target):
    """Count Q(y)=4^t n, coefficients·y=target mod odd h, modulo MOD."""
    target = target*pow(2, -t, h) % h

    def selected(v):
        return int(sum(a*b for a, b in zip(coefficients, v)) % h == target)

    vectors = ((x, y, z) for x, y, z in product(range(h), repeat=3)
               if (x*x+y*y+3*z*z-n) % h == 0)
    states = {v: i for i, v in enumerate(vectors)}
    # Track opposite-parity inputs and one scalar for all selected outputs.
    m = len(states)
    transition = nmod_mat(m+1, m+1, MOD)
    initial = nmod_mat(m+1, 1, MOD)
    transition[m, m] = 1
    for v in ternary(n):
        if (v[0]-v[2]) % 2:
            i = states[tuple(x % h for x in v)]
            initial[i, 0] += 1
        initial[m, 0] += selected(v)

    half = pow(2, -1, h)
    for (x, y, z), i in states.items():
        a = (x+3*z)*half % h
        for sign in (-1, 1):
            c = sign*(x-z)*half % h
            transition[states[y, a, c], i] += 1
            transition[m, i] += selected((a, y, c))+selected((y, a, c))
    return int(((transition**t)*initial)[m, 0])


def check_grid(p, b):
    """Classify every point independently by its projective line modulo p."""
    n = 1+b*p*p
    points = Counter(line(v, p) for v in quaternary(n))
    triples = list(ternary(b))
    seen = set()
    dyadic_points = dyadic_lines = 0
    h = 1
    while h*h*n < (p*p-h)**2:
        directions = {line(v, p) for v in quaternary(h*h) if gcd(*v) == 1}
        assert seen.isdisjoint(directions)
        seen.update(directions)
        total = sum(points[d] for d in directions)
        assert total == corrected(h, b, n, triples)
        if gcd(h, n) > 1:
            print("Shared factor P, B, h, baseline, actual", p, b, h,
                  baseline(h, b, triples), total)
        if h & (h-1) == 0:
            dyadic_points += total
            dyadic_lines += len(directions)
            assert dyadic_lines == 2*h*h+1
            assert dyadic_points == 6*count(h*h*b)[0]
        h += 1

    # Compare individual two-, three- and four-active lines to the transfer.
    for v, denominator, coefficients, numerator in (
        ((3, 4, 0, 0), 5, (1, 0, 0), 4*pow(3, -1, 5)),
        ((1, 0, 0, 4), 7, (0, 0, 1), 4),
        ((1, -2, -2, 0), 3, (1, 1, 0), -1),
        ((2, -1, -1, -1), 3, (1, 1, 3), -1),
        ((6, -1, -3, -1), 7, (1, 3, 3), -1),
    ):
        if denominator < h:
            target = numerator*pow(p, -1, denominator)
            estimate = 2*restricted(b//4, 1, denominator, coefficients, target)
            assert points[line(v, p)] == estimate
    for sign in (-1, 1):
        assert points[line((1, 0, 0, sign), p)] == 2*(len(triples)-count(b//4)[0])
        if p == 31:
            root = 2**2*(p-2)
            assert (root*root-2) % (p*p) == 0
            assert (points[line((1, sign, 0, 0), p)] == 0) == (2*n < root*root)
    print("P, B, largest h, directions, covered, total", p, b, h-1,
          len(seen), sum(points[d] for d in seen), sum(points.values()))


def check_prime_powers():
    # At B=4 use y=(2,0,0), so the plane condition fixes one coordinate.
    triples = list(ternary(4))
    for q, p, valuation in ((5, 31, 1), (5, 691, 2), (13, 43, 1), (13, 5443, 2)):
        n = 1+4*p*p
        h = q*q
        assert gcd(n, h) == q**valuation
        x = -pow(2*p, -1, h)
        solutions = sum((1+x*x+y*y+3*z*z) % h == 0
                        for y, z in product(range(h), repeat=2))
        assert 6*len(triples)*solutions == corrected(h, 4, n, triples)
        print("Local q, min(v_q(N),2), plane solutions", q, valuation, solutions)


def check_transfer():
    for h, coefficients in ((5, (1, 0, 0)), (7, (1, 3, 3))):
        for t in range(5):
            raw = Counter(sum(a*b for a, b in zip(coefficients, v)) % h
                          for v in ternary(10*4**t))
            for target in range(h):
                assert restricted(10, t, h, coefficients, target) == raw[target]


def record():
    t = (S-1)//2
    e = RECORD-t-15
    assert 2*e+S == 2*RECORD-29 and 3*SIZE < 2**28
    print("Largest dyadic exponent and exponent in line count", e, 2*e+1)
    for j, scaled, expected, shell in zip(PAIR, (384, 392),
                                          (344373573, 272316301), (60, 72)):
        k = 3*j+2
        assert count(2*k) == (192, 192)
        for exponent, steps, answer in ((61, 1, scaled), (RECORD, t, expected)):
            target = 4*pow(3*(pow(2, exponent, 5)-1), -1, 5)
            result = 2*restricted(2*k, steps, 5, (1, 0, 0), target) % MOD
            assert result == answer
            if steps == 1:
                assert result == 2*sum((x-target) % 5 == 0 for x, _, _ in ternary(8*k))
            print("Label, exponent, (3,4) direction mod", MOD, j, exponent, result)
        b = k*pow(2, S, 11) % 11
        assert (1+b*(pow(2, RECORD, 11)-1)**2) % 11
        chi = pow(-3*b, 5, 11)
        assert chi in (1, 10) and 6*(11-(1 if chi == 1 else -1)) == shell
        print("Label and shell 11 multiplier of r(B)", j, shell)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    started = process_time()
    for case in ((31, 4), (31, 16), (43, 4), (43, 28)):
        check_grid(*case)
    check_prime_powers()
    check_transfer()
    record()
    print("CPU seconds", round(process_time()-started, 3))
