"""Exact recovery of triangle owners from discriminant projections."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, isqrt

from gfn_theta_line_circle_unit import edges, owns, sign


def floor_fraction(numerator, denominator, order):
    """Greatest rational through the target with denominator at most order."""
    target = Fraction(numerator, denominator)
    if target.denominator <= order:
        return target.numerator, target.denominator
    n, d = numerator, denominator
    p0, q0, p1, q1 = 0, 1, 1, 0
    while True:
        step, remainder = divmod(n, d)
        if q0+step*q1 > order:
            break
        p0, q0, p1, q1 = p1, q1, p0+step*p1, q0+step*q1
        n, d = d, remainder
    step = (order-q0)//q1
    if p1*denominator <= numerator*q1:
        return p1, q1
    return p0+step*p1, q0+step*q1


def window(r, d, order):
    j, a = floor_fraction(r, d, order)
    while d*j >= (r-1)*a:
        yield j, a
        if not j:
            break
        previous = order-(order-pow(j, -1, a)) % a
        j, a = (previous*j-1)//a, previous


def recover(n, delta, u, v, order, tally):
    h = gcd(u, v, delta)
    if n % h:
        tally["content rejection"] += 1
        return
    d = delta//h
    assert gcd(u//h, d) == 1
    r = (-v//h*pow(u//h, -1, d)-1) % d+1
    steps = 0
    for j, a in window(r, d, isqrt(delta)):
        steps += 1
        c = r*a-d*j
        if 2*a*a-c*c != delta or a > order:
            continue
        x, rem = divmod(2*a*u+c*v, delta)
        y, other = divmod(c*u+a*v, delta)
        assert not rem and not other and x*x-2*y*y == n
        if gcd(a, c) > 1:
            tally["nonprimitive"] += 1
            continue
        if 0 < 2*y < x and owns(x, y, edges(a, c, order)):
            yield a, c, x, y
    assert steps <= h+1
    tally["fraction visits"] += steps


def fractions_test():
    cases = boundaries = 0
    for order in range(1, 30):
        all_pairs = [(j, a) for a in range(1, order+1)
                     for j in range(a+1) if gcd(j, a) == 1]
        all_pairs.sort(key=lambda row: Fraction(*row), reverse=True)
        for d in (1, 3, 7, 13, 19, 29, 43, 64):
            for r in range(1, d+1):
                expected = [(j, a) for j, a in all_pairs if (r-1)*a <= j*d <= r*a]
                assert list(window(r, d, order)) == expected
                boundaries += sum(j*d == r*a for j, a in expected)
                cases += 1
    print("Rational windows and closed upper endpoints", cases, boundaries)


def all_points(n, directions):
    """Determine the owner by its absolute projection error and a left tie."""
    hits = set()
    for y in range(2, isqrt(n//2)+1, 2):
        x = isqrt(n+2*y*y)
        if x*x-2*y*y != n or 2*y >= x:
            continue
        a, c = min(directions, key=lambda t: (abs(2*t[0]*y-t[1]*x), Fraction(t[1], t[0])))
        hits.add((a, c, x, y))
    return hits


def projected_checks():
    tally = Counter()
    for order, low, high in ((2, 9, 513), (5, 9, 1025), (9, 9, 1025), (17, 1033, 3073)):
        owners = defaultdict(list)
        for a in range(1, order+1):
            for c in range(a+1):
                if gcd(a, c) == 1:
                    owners[2*a*a-c*c].append((a, c))
        tally["repeated discriminants"] += sum(len(values) > 1 for values in owners.values())
        directions = [pair for values in owners.values() for pair in values]
        for n in range(low, high+1, 8):
            expected = all_points(n, directions)
            result = set()
            width = 4*(1+isqrt(n))//order
            reset = False
            for delta in range(1, 2*order**2+1):
                start = isqrt((n*delta-1)//2)+1
                stop = isqrt((n*delta+width**2)//2)
                for u in range(start, stop+1):
                    square = 2*u*u-delta*n
                    root = isqrt(square)
                    if root*root != square:
                        continue
                    h = gcd(delta, u, root)
                    reset |= 1 < gcd(delta, n) < n
                    recovered = []
                    for v in {root, -root}:
                        found = set(recover(n, delta, u, v, order, tally))
                        actual = set()
                        for a, c in owners.get(delta, ()):
                            x, rem = divmod(2*a*u+c*v, delta)
                            y, other = divmod(c*u+a*v, delta)
                            if not rem and not other and (a, c, x, y) in expected:
                                actual.add((a, c, x, y))
                        assert found == actual and not result.intersection(found)
                        recovered.extend((v, record) for record in sorted(found))
                        tally["signed equalities"] += 1
                        tally["needed negative"] += len(found)*(v < 0)
                        tally["zero"] += len(found)*(v == 0)
                        tally["upper endpoint"] += sum(c == 0 for _, c, _, _ in found)
                        tally["content needed"] += len(found)*(h > 1)
                        tally["imprimitive points"] += sum(gcd(x, y) != 1 for _, _, x, y in found)
                        result.update(found)
                    assert h != 1 or len(recovered) <= 1
                    if len(recovered) > 1:
                        if not tally["ambiguous"]:
                            print("First ambiguous B, N, delta, u, h, owners",
                                  order, n, delta, u, h, recovered)
                        tally["ambiguous"] += 1
            assert expected == result
            signed = sum(sign(x, y) for _, _, x, y in result)
            gaussian = sum((-1)**b for b in range(1, isqrt(n//16)+1)
                           if isqrt(n-16*b*b)**2 == n-16*b*b)
            if isqrt(n)**2 != n:
                assert signed == (-1)**(n//8)*gaussian
            if reset:
                tally["reset signed losses"] += signed != 0
                assert any(n % p == 0 for p in range(2, isqrt(n)+1))
            tally["norms"] += 1
            tally["points"] += len(result)
    print("Projection census", dict(tally))
    for key in ("repeated discriminants", "nonprimitive", "needed negative", "zero",
                "content needed", "imprimitive points", "reset signed losses",
                "upper endpoint", "ambiguous"):
        assert tally[key], key


def root_checks():
    tests = large = valid = 0
    for bits in range(4, 12):
        modulus = 1 << bits
        counts = Counter(2*x*x % modulus for x in range(modulus))
        for residue, count in counts.items():
            order = (gcd(residue, modulus)).bit_length()-1
            assert count**2 <= 64 << order
            large += count > 8
            tests += 1
        for d, height, width in product((1, 5, 13), (1, 4, 16), (16, 64)):
            frequencies = Counter(gcd(h*v*v+d, modulus) for h in range(height | 1, 2*height, 2)
                                  for v in range(-width//height, width//height+1) if v % 2)
            for j in range(bits+1):
                actual = sum(count for power, count in frequencies.items() if power >= 1 << j)
                assert actual*(1 << j) <= 8*width+4*isqrt(width)*(1 << j)
                valid += 1
    assert large
    print("Binary root bounds, singular excesses, dyadic tail counts", tests, large, valid)


def same_sign_witness():
    n, delta, u, v, order = 2_285_633, 119, 11_662, 119, 10
    assert 2*u*u-v*v == delta*n
    expected = {(8, 3, 1571, 302), (10, 9, 1969, 892)}
    candidates = [(a, c) for a in range(1, order+1) for c in range(a+1)
                  if gcd(a, c) == 1]
    direct = {(a, c, x, y) for a, c, x, y in all_points(n, candidates)
              if a*x-c*y == u and 2*a*y-c*x == v}
    found = set(recover(n, delta, u, v, order, Counter()))
    assert found == expected == direct
    assert sum(sign(x, y) for _, _, x, y in found) == 2
    print("Same-sign witness", sorted(found))


def margins():
    for b in range(54_580_000, 54_582_001):
        step, log_x, rank_bits = 112_000_000, 166_096_418, 23
        log_d, log_v = 2*b+1, 2+log_x-b
        assert log_d < log_v and log_d+1 < 2**27
        assert 2*(2+log_x-step-48_402_916) < log_d
        weighted = 1+max(log_v, (log_v+step+24+1)//2)
        cost = rank_bits+54+28+2+6+3+25+2_063_687+log_d+1+weighted-171_700_000
        assert cost < 51_300_000
    print("Last width, upper exponent", b, cost)


if __name__ == "__main__":
    fractions_test()
    projected_checks()
    same_sign_witness()
    root_checks()
    margins()
