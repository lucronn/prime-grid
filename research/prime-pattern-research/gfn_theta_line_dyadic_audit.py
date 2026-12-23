"""Independent finite checks for the binary bands on the positive prime progression."""

from collections import Counter
from itertools import product
from math import gcd, isqrt

from gfn_theta_line_dyadic import lifted, short_indices


def dimensions():
    for drop, j, t, step, boxes in (
        (38_000_000, 78_999_968, 155_000_032, 2_950_000, 13),
        (39_000_000, 78_000_080, 156_000_112, 52, 750_001),
        (39_000_000, 78_025_000, 156_025_032, 24_970, 1_562),
    ):
        ell = drop+12
        assert (boxes-1)*step < ell <= boxes*step
        assert 2*ell+step+2 < j and 2*ell <= t-j
        h = 166_096_404-drop
        assert h-j-48_584_794 >= 48
        bits = 332_192_808-h-t-48_402_919-30
        assert bits > 666_639
        print("Boxes, area gap, precision gap, start bits", boxes, j-2*ell-step-2,
              t-j-2*ell, bits)


def polynomials(precisions):
    cases = Counter()
    for bits, unit, m, shift in product(precisions, (-13, -3, 7, 17), (0, 1, 2), (0, 3)):
        leading = unit << (2*m)
        size = isqrt(1 << (bits-2*m))
        # Pick linear terms both with and without a factor shared by the leading term.
        for linear in (-17, -6, -1, 0, 7, 18, -2*leading*(size-1)):
            root = size-1
            constant = -root*(linear+leading*root)
            for term in (constant, constant-1, constant+2, constant+(1 << (bits-1)),
                         0, (1 << bits)-1):
                a, b, c = leading << shift, linear << shift, term << shift
                answer = short_indices(a, b, c, bits+shift, size)
                expected = [z for z in range(size) if (a*z*z+b*z+c) % (1 << (bits+shift)) == 0]
                assert answer == expected and len(answer) <= 2
                cases[len(answer)] += 1
    assert all(cases[n] for n in range(3))
    print("Literal polynomials", sorted(cases.items()))


def double_hits():
    counts = Counter()
    first = {}
    for ell in (2, 3, 4):
        square = 1 << (2*ell)
        for extra in range(3, 7):
            j = 2*ell+extra
            C = 1 << j
            for m in range(3, 2*C, 2):
                # Simultaneous hits force n = m² modulo 2L².
                n = m*m % (2*square)
                if n > 17 or not 6*m < C*n//4 < (square//2+4)*m:
                    continue
                for g in range(1, (C*n//4-5*m)//square+1):
                    mid = C*n//4
                    offset = m+g*square
                    if (n+mid*mid-offset*offset) % (4*m*square):
                        continue
                    A = 1+C//2*(mid-offset)
                    B = 1+C//2*(mid+offset)
                    J = m*C
                    if not (A//J == 2 and B//J < square//2 and A+J < B-J):
                        continue
                    if (A+J)*(B-J) >= J*J*square:
                        continue
                    assert gcd(A, J) == 1
                    d = A % J
                    expected = [(A, B), (A+J, B-J)]
                    literal = [(d+J*x, B % J+J*y) for x in (2, 3) for y in range(1, square//2)
                               if ((d+J*x)*(B % J+J*y)-1) % (J*C*square) == 0]
                    assert literal == expected
                    got = list(lifted(d, J, j, 2*ell, ell, 1, Counter()))
                    assert [pair for pair in got if 2 <= pair[0]//J < 4] == expected
                    tags = ["ordered"]
                    if all(gcd(a, b) == 1 for a, b in expected):
                        tags.append("coprime")
                        if all(a*b % 3 == 2 for a, b in expected):
                            tags.append("residue")
                    for tag in tags:
                        first.setdefault(tag, (ell, j, m, n, g, d, expected))
                        counts[tag] += 1
    assert counts["ordered"]
    for key in first:
        print("Double row", key, counts[key], first[key])


def panel():
    J = 13 << 8
    H = J << 12
    expected = []
    prime_count = 0
    for k in (1, 4):
        n = H*k+1
        divisors = [1]
        remaining = n
        p = 3
        while p*p <= remaining:
            powers = [1]
            while remaining % p == 0:
                remaining //= p
                powers.append(powers[-1]*p)
            if len(powers) > 1:
                divisors = [d*v for d in divisors for v in powers]
            p += 2
        if remaining > 1:
            divisors += [d*remaining for d in divisors]
        prime_count += len(divisors) == 2
        expected.extend((k, a, n//a) for a in divisors if 1 < a < n//a)
    observed = []
    stats = Counter()
    for d in range(1, J, 2):
        if d % 13 == 0:
            continue
        if d > 1:
            b = pow(d, -1, H)
            if d < b and (d*b-1)//H in (1, 4):
                observed.append(((d*b-1)//H, d, b))
        for a, b in lifted(d, J, 8, 4, 2, 1, stats):
            k, rem = divmod(a*b-1, H)
            if a < b and not rem and k in (1, 4):
                observed.append((k, a, b))
    assert sorted(observed) == sorted(expected)
    for count in range(3):
        prefix = [(k, a, b) for k, a, b in observed if k <= 3*count-2]
        assert (count+sum(gcd(a, b) == 1 for k, a, b in prefix)) % 2 == (
            count-len({k for k, a, b in expected if k <= 3*count-2})) % 2
    print("Panel primes, outer, central", prime_count, sum(a < J for k, a, b in observed),
          sum(a >= J for k, a, b in observed))


if __name__ == "__main__":
    dimensions()
    polynomials((5, 7, 8, 10, 11))
    polynomials((13, 17))
    double_hits()
    panel()
