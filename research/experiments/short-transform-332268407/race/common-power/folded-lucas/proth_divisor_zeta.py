"""Check a Mellin error bound and an exact Hasse-series suffix signal."""

from fractions import Fraction as F
from math import comb, isqrt, prod


def target_bounds():
    # Logarithms from ln(x)=2 atanh((x-1)/(x+1)).
    u = F(17, 37)
    log_lower = 2 * sum(u**j / j for j in range(1, 15, 2))
    log_upper = 2 * (F(1, 3) + F(1, 81) + F(1, 5*3**5) / (1 - F(1, 9)))
    assert log_upper < F(7, 10)
    assert F(27, 10)**2 < F(59, 8) < F(15, 2) < F(11, 4)**2
    assert log_lower - F(11, 2) * F(22, 7) / 18 > log_upper / 22
    m = 332_192_808
    assert m + 178 < 2**29
    degree_exponent = m - 40
    assert degree_exponent >= 4  # Then 12r+10 <= 13*2^(m-40).
    loss = F(13, 2**((m - 1) - degree_exponent - 29))
    assert F(1, 22) - loss > F(1, 34)
    assert 2**8 * 9**4 < 8**10
    assert 2**9 * 9**2 < 8**8
    print("maximum degree exponent, signed error exponent denominator", m-40, 34)


def evaluate(poly, z):
    value = 0
    for c in reversed(poly):
        value = z*value + c
    return value


def identity_checks():
    tests = 0
    for r in range(7):
        order = 2*r + 1
        p = tuple((-1)**k * (2*k + 1) for k in range(r+1))
        q = tuple(k + 1 for k in range(r+1))
        for pieces in (1, 3, 13):
            h = F(1, 16 * pieces * (order+1))
            for offset in (0, h/3, h):
                nodes = [F(59, 8) + offset + 2*i*h for i in range(order+1)]
                assert F(59, 8) <= min(nodes) and max(nodes) <= F(15, 2)
                left = 0
                for z in nodes:
                    kernel = sum(1/(z+k*k) for k in range(1, r+5))
                    value = evaluate(q, z)**2 * kernel - evaluate(p, z) * evaluate(q, z)
                    left += value / prod(z - w for w in nodes if w != z)
                right = sum(F(evaluate(q, -k*k)**2, 1) / prod(z+k*k for z in nodes)
                            for k in range(1, r+5))
                assert (-1)**order * left == right
                norm = evaluate(q, nodes[-1])
                bound = norm**2 / ((r+1)**2 * ((r+1)**2 + 8)**(4*r+2))
                assert right >= bound
                tests += 1
    print("exact divided differences", tests)


def stieltjes_checks():
    # Finite positive measure with atoms 1/k² and weights 1/k².
    atoms = [F(1, k*k) for k in range(1, 11)]
    def moment(j):
        return sum(t**(j+1) for t in atoms)

    tested = 0
    for z in (F(1, 8), F(1), F(59, 8), F(15, 2), F(9)):
        exact = sum(t/(1 + z*t) for t in atoms)
        for r in range(10):
            partial = sum((-z)**j * moment(j) for j in range(r))
            remainder = (-z)**r * sum(t**(r+1) / (1 + z*t) for t in atoms)
            assert exact == partial + remainder
            assert abs(remainder) >= z**r / (1+z)
            if z <= 1:
                assert abs(remainder) <= exact
            tested += 1
        # One-node Gaussian rule and the exact positive squared-polynomial error.
        center = moment(1) / moment(0)
        approximation = moment(0) / (1 + z*center)
        error = sum(t * (t-center)**2 / (1 + z*t) for t in atoms) / (-1/z-center)**2
        assert exact == approximation + error and 0 < approximation < exact
        tested += 1
    print("exact Euler and Gaussian remainders", tested)


def hasse(s):
    row = [j**s - j**(s//2) for j in range(s+1)]
    for k in range(s+1):
        yield F((-1)**k * row[0], k+1)
        row = [b-a for a, b in zip(row, row[1:])]


def prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n)+1))


def hasse_checks():
    terms = suffixes = weighted = positives = 0
    for m, w in ((4, 1), (4, 7), (4, 13), (6, 1), (6, 7), (6, 13), (8, 1)):
        base = 1 << m
        s = base*w
        modulus = 4
        active = [base*h for h in range(1, w+1) if w % h == 0 and prime(base*h+1)]
        positives += len(active)
        rows = list(hasse(s))
        signal = sum(rows)
        for k, value in enumerate(rows):
            target = F(k, k+1) if k in active else F(0)
            assert (value - target) % modulus == 0
            terms += 1
        for a in (-3, -2, 1, 2, 5):
            transformed = sum((k*k+3*k+5) * a**k * value for k, value in enumerate(rows))
            assert (transformed - 3*signal) % modulus == 0
            weighted += 1
        cuts = {0, 1, s//2, s-1, s, s+1, *(k+j for k in active for j in (-1, 0, 1))}
        for r in sorted(cuts):
            value = sum((-1)**r * comb(k, r) * rows[k] for k in range(r, s+1))
            hits = [k for k in active if k >= r]
            assert (value - sum(F(k, k+1) for k in hits)) % modulus == 0
            assert (value + F(1, 2)) // 1 % modulus == len(hits)
            suffixes += 1
    print("Hasse terms, active terms, exponential weights, suffixes",
          terms, positives, weighted, suffixes)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    target_bounds()
    identity_checks()
    stieltjes_checks()
    hasse_checks()
