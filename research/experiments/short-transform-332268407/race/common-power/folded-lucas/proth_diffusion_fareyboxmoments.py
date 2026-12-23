"""Collision summaries on the six-coordinate grid, with small exact checks."""

from itertools import product
from math import gcd
from time import process_time

from flint import ctx, fmpz, fmpz_mat, fmpz_poly


def ranks():
    """Cyclic rank of the translated weighted gcd profile over the rationals."""
    for n, e in ((77, 8), (77, 6), (121, 10), (169, 8), (83, 8)):
        radix = 32
        frequencies = [0]*n
        for digits in product(range(2), repeat=5):
            high = sum(d*radix**j for j, d in enumerate(digits, 1))
            for i in range(e+1):
                frequencies[(i+high) % n] += 1
        correlation = [sum(w*frequencies[(i+k) % n] for i, w in enumerate(frequencies))
                       for k in range(n)]
        kernel = [0] + [gcd(i, n)-1 for i in range(1, n)]
        values = [sum(w*kernel[(i+k) % n] for i, w in enumerate(correlation))
                  for k in range(n)]
        z = fmpz_poly([0, 1])
        rank = n-(z**n-1).gcd(fmpz_poly(values)).degree()
        assert rank == (0 if fmpz(n).is_prime() else n-gcd(n, e+1)+1)
        print("Period, low length, rank", n, e+1, rank)


def witness(n, e, radix, p):
    if p <= e//2:
        return list(range(p)), list(range(p, 2*p))
    seen = {}
    for digits in product(range(2), repeat=5):
        high = sum(d*radix**j for j, d in enumerate(digits, 1))
        for low in range(e//2+1):
            residue = (high+low) % p
            if residue in seen:
                (left, x), (right, y) = sorted((seen[residue], (high, low)))
                assert left < right
                offset = y-x
                first = offset-e//2
                previous = first-1
                gaps = []
                for j in range(first, offset+1):
                    if gcd(n, right-left+j) > 1:
                        gaps.append((j-previous, j))
                        previous = j
                width, target = max(gaps)
                lo = max(-target, 0)
                hi = max(target, 0)
                assert max(hi, lo)+width-1 <= e
                return [left+lo+i for i in range(width)], [right+hi+i for i in range(width)]
            seen[residue] = high, low
    raise AssertionError("pigeonhole failure")


def collision_matrix(n, points):
    return [[int(x != y and gcd(n, x-y) > 1) for y in points] for x in points]


def moments(values, degree):
    return [sum((x-y)**j for x in values for y in values) for j in range(degree+1)]


def grid_checks():
    for e, s in ((8, 13), (16, 7), (64, 13), (128, 1), (256, 1)):
        radix = 4*e
        n = 1+928*s*s*radix**6
        factors = fmpz(n).factor()
        p, omega = int(factors[0][0]), len(factors)
        assert p <= (e//2+1)*32
        left, right = witness(n, e, radix, p)
        m = len(left)
        assert m == len(right)
        if p > e//2:
            assert m*omega >= e//2+1
        points = left+right
        matrix = collision_matrix(n, points)
        for i in range(m):
            assert matrix[i][m+i] == 1 and not any(matrix[i][:m+i])
            assert not any(matrix[m+i][m:])
        rank = fmpz_mat(matrix).rank()
        assert rank == 2*m
        print("E, multiplier, least prime, distinct factors, width, rank", e, s, p, omega, m, rank)
        if e == 256:
            assert m >= 32
            samples = [[left[j] for j in range(32) if j.bit_count() % 2 == side]+[right[0]]
                       for side in (0, 1)]
            summaries = [moments(row, 5) for row in samples]
            assert summaries[0] == summaries[1]
            flags = [sum(map(sum, collision_matrix(n, row))) for row in samples]
            assert flags == [2, 0]
            print("First left and right points", left[0], right[0])
            print("Common moments through degree five", summaries[0], "ordered hits", flags)


def bounds():
    exponent = 49_365_167
    max_bits = 332_192_807+63
    omega = max_bits//24
    assert omega < 1 << 24
    entries = exponent+5*1_000_000+1
    assert entries < 1 << 28 and max_bits < 1 << 29
    width_bits = exponent-1-24
    order_bits = (width_bits-28)//2
    assert 2*order_bits+28 <= width_bits
    print("Strict lower exponent on width, moment order exponent", width_bits, order_bits)


if __name__ == "__main__":
    ctx.threads = 1
    before = process_time()
    bounds()
    grid_checks()
    ranks()
    print("CPU seconds", round(process_time()-before, 5))
