"""Start-bit ranks of binary Euler answers with a common random stride."""

from collections import Counter
from fractions import Fraction as F
from math import factorial, gcd, isqrt

from flint import fmpz

from quadratic_line_radius_strip_kernel import binary_rank
from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_singular_hecke import divisor_mark


def production():
    start, stride, cut = 166_098_000, 166_097_000, 1000
    low, high = 80, 500
    height, modulus, lo, hi = 117_510_945, 166_085_108, 332_192_807, 332_192_854
    root = (hi+1)//2
    assert modulus+start+300 < lo and modulus+stride+46+300 < lo
    assert hi == lo+47 and hi < 3*height-2
    assert modulus+cut < lo-2*high-1 and 2*high <= cut
    assert hi*F(".694") < 2**28
    error_bits = start-(root+30+cut+29+high)
    main_bits = start-cut-2*high-29
    square_bits = 3+root-height+high+22
    assert error_bits >= 14 and main_bits-1 > square_bits
    assert lo-2*high > lo+2-height
    print("GRH margin bits, main exponent, square exceptions exponent",
          error_bits, main_bits, square_bits)

    def correction(bits):
        return 1/(2*(bits*F(".693"))**2)

    survival = F(low, high)*(1+correction(low))/(1-correction(high))
    inverse = F(high, low)*(1+correction(high))/(1-correction(low))
    assert inverse < 7 < sum(F(2**j, factorial(j)) for j in range(6))
    assert stride > 20*high+5+200
    tail = F(2**21, factorial(21))
    lower = 1-survival-tail-F(1, 2**low)-F(1, 2**199)
    assert lower > F(".8399")
    print("Avoidance cap, remainder, finite stride floor",
          float(survival), float(tail), int(lower*10**12)/10**12)
    # Rosser-Schoenfeld prime-count bounds at 2^499 and 2^500.
    supply = F(2**500, 500)/F(".694")-F("1.25506")*2**499/(499*F(".693"))
    assert supply > 2**488 > hi
    bits_year = 8*320*10**9*365*86400
    print("Whole years at 320 GB/s for one bit per mode",
          (2**low-2**22+1)//bits_year, 498-bits_year.bit_length())


def geometry(height):
    D, J = 2**height, 2**22
    m = 3*D
    X = 2*m*J
    C = X+D*(2*pow(D, -1, 3) % 3)-1
    direction = next(t for t in range(4*J+1, 4*J+100)
                     if t % 7 == 0 and t % 49 and t % 11)
    S = m*direction
    assert C+m*(J-1) < S and 16*S < D**3//4
    return C, m, S, J


def minor(height, R, a, screened, stats):
    C, m, S, J = geometry(height)
    K = 128
    if screened:
        p, width, target = 11, 11, 3
        shift = 1
    else:
        p, width, target = 7, 4, 0
        shift = R*(S//(m*p)) % p
    base = C+(a+target*R)*S
    first = -base*pow(m, -1, p) % p
    lows = [first+p*(shift*h % p) for h in range(width)]
    assert len(set(lows)) == width and max(lows) < K
    powers = p*p

    def label(row, column, j):
        return C+m*(lows[row]+K*column)+(a+j*R)*S

    def exceptions(col, candidate):
        for row in range(col, width):
            for j in ((target,) if screened else range(4)):
                if row == col and j == target:
                    continue
                n = label(row, candidate, j)
                assert n % p == 0 and n % powers
                if isqrt(n//p)**2 == n//p:
                    return True
        return False

    columns = []
    for col, low in enumerate(lows):
        residue = -(base+m*low)*pow(m*K, -1, powers) % powers
        for candidate in range(residue, J//K, powers):
            n = label(col, candidate, target)
            assert n % powers == 0
            if fmpz(n//powers).is_prime() and not exceptions(col, candidate):
                columns.append(candidate)
                break
    assert len(set(columns)) == width
    stats["columns"] += width
    prefixes = [[0]*width for _ in range(4)]
    for row in range(width):
        for col, column in enumerate(columns):
            allowed = gcd(label(row, column, 0), S) == 1
            if not screened:
                assert not allowed
            if row == col and screened:
                assert allowed
            parity = 0
            for j in range(4):
                n = label(row, column, j)
                assert n % 24 == 7 and gcd(n, m) == 1
                parity ^= divisor_mark(n)
                if parity and (allowed or not screened):
                    prefixes[j][row] |= 1 << col
                stats["labels"] += 1
    if screened:
        earlier, later = prefixes[2:]
        matrices = [[x ^ y for x, y in zip(earlier, later)]]
        ranks = [binary_rank(earlier), binary_rank(later)]
        assert sum(ranks) >= width
        stats["minimum larger rank"] = min(stats.get("minimum larger rank", width),
                                           max(ranks))
    else:
        matrices = prefixes
    for matrix in matrices:
        assert all(row % (2 << i) == 1 << i for i, row in enumerate(matrix))
        assert binary_rank(matrix) == width
        stats["minors"] += 1


def literal(heights):
    checks = 0
    for height in heights:
        D = 2**height
        m = 3*D
        C = 8*m+D*(2*pow(D, -1, 3) % 3)-1
        S = 35*m
        top = (C+3*m+15*S-7)//24
        series = euler_product(top, (1, 2, 4))
        for R in (1, 2, 4):
            stride = R*S//24
            quotient = series
            shift = stride
            while shift <= top:
                quotient ^= quotient << shift
                shift *= 2
            for a in range(R):
                for u in range(4):
                    parity = 0
                    for j in range(4):
                        n = C+m*u+(a+j*R)*S
                        parity ^= divisor_mark(n)
                        assert (quotient >> ((n-7)//24)) & 1 == parity
                        checks += 1
    print("Literal heights, coefficients", heights, checks)


if __name__ == "__main__":
    production()
    assert 175 % 24 == 7 and 175 % 7 == 0 and 175 % 49 and divisor_mark(175)
    for heights in ((17, 18), (19, 20)):
        stats = Counter()
        for height in heights:
            for R in (1, 2, 4):
                for a in range(R):
                    for screened in (False, True):
                        minor(height, R, a, screened, stats)
        print("Heights, ranks and labels", heights, dict(stats))
    literal((4, 5))
    literal((6, 7))
