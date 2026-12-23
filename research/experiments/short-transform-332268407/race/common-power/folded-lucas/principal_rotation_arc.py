"""Count false primitive norm matches and check the prize-scale inequalities."""
from fractions import Fraction
from math import gcd, isqrt

from principal_window import FIRST


def box(j):
    radius = 1 << j
    # Repeated floor square roots give the floor of the 256th root.
    width = radius**255
    for _ in range(8):
        width = isqrt(width)
    x0 = 4*radius
    y0 = isqrt(3*radius**2//5)+1
    return 1+40*radius**2, width, x0, y0


def matches(j, modulus):
    """Solve the two square roots modulo 3^s separately for each admissible Y."""
    n, width, x0, y0 = box(j)
    assert width < modulus
    exponent = (2*(modulus//3)+2)//4
    points = set()
    for y in range(y0, y0+width):
        if y % 3 == 0:
            continue
        root = pow(n-40*y*y, exponent, modulus)
        for sign in (-1, 1):
            x = x0+(sign*root-x0) % modulus
            if x >= x0+width or x % 10 != 1 or gcd(x, y) != 1:
                continue
            q = x*x+40*y*y
            assert q > n and (q-n) % modulus == 0
            points.add((x, y))
    return points


def independent(j, modulus):
    """Enumerate X instead. Lift each Y root one ternary digit at a time."""
    n, width, x0, y0 = box(j)
    points = set()
    for x in range(x0+(1-x0) % 10, x0+width, 10):
        if x % 3 == 0:
            continue
        rhs = n-x*x
        root, power = 1, 3
        while power < modulus:
            digit = ((rhs-40*root*root)//power * pow(80*root, -1, 3)) % 3
            root += digit*power
            power *= 3
        for sign in (-1, 1):
            y = y0+(sign*root-y0) % modulus
            if y < y0+width and gcd(x, y) == 1:
                points.add((x, y))
    return points


def controls():
    checked = 0
    brute = 0
    for j in (8, 9, 10, 11, 12, 14, 16, 18):
        n, width, x0, y0 = box(j)
        modulus = 1
        while modulus < 1 << j:
            modulus *= 3
        while modulus**4 <= 1 << (5*j):
            points = matches(j, modulus)
            assert points == independent(j, modulus)
            checked += 1
            if j <= 11:
                direct = {(x, y) for x in range(x0, x0+width) if x % 10 == 1
                          for y in range(y0, y0+width)
                          if (x*x+40*y*y-n) % modulus == 0 and gcd(x, y) == 1}
                assert points == direct
                brute += 1
            print(j, modulus, len(points), "normalized", round(len(points)*modulus/width**2, 4))
            modulus *= 3
    print("independent comparisons, brute force", checked, brute)


def inequalities():
    """Bound all constants uniformly from the smallest j. Use rational arithmetic."""
    j = (FIRST-3)//2
    assert j == 166_096_402
    assert Fraction(2*j+6, 21)+6*2**13+Fraction(2**22, 21) < Fraction(j, 10)
    # (e+1)2^(-e/21) <= 64 for e<64, then decreases.
    assert 66**21 < 2*65**21 and 65**21 < 64**21*2**64
    assert 3**21 < (2**13)*2**21
    alpha = Fraction(5, 4)
    width = Fraction(255, 256)
    small, large = Fraction(1, 9), Fraction(16, 25)
    divisor = Fraction(1, 10)
    mass = 2*width-alpha
    gaps = (mass-small-alpha/2, 2*width-2+small-divisor,
            mass-divisor-large, mass-2+2*large)
    assert min(gaps) > Fraction(1, 500)
    # L >= R^width/2, B >= R^small/2, D >= R^large/2.
    # 1+ln M <= 2j. All errors relative to L²/M sum to <= 2048*j²*2^(-j/500).
    assert 320+656+8+160 <= 2048
    assert 90*2048*j*j < 1 << (j//500)
    # (1+1/j)^1000 < 2, so j²*2^(-j/500) decreases.
    assert (j+1)**1000 < 2*j**1000
    print("error exponent gaps", *(str(gap) for gap in gaps))
    print("leading bits, false pair count exceeds two to the power",
          j//256-1, int(mass*j)-6)


if __name__ == "__main__":
    inequalities()
    controls()
