"""Check the larger signed offsets by exact inverse pairs and exponent bounds."""

from fractions import Fraction
from time import process_time

from proth_eta import COUNT, EXPONENT


def check_bounds():
    r = (EXPONENT+1)//4
    depth = (r+21)//3
    assert 4*r == EXPONENT+1 and r == 3*depth-21
    assert depth == 27_682_741 and COUNT == 1 << 26
    offset = (5*depth-100)//9
    assert offset == 15_379_289
    assert r+depth+1-(offset+2) == 95_351_653
    assert 100+9*offset <= 5*depth < 100+9*(offset+1)
    assert 300+offset < depth
    assert 300+3*offset < 2*depth
    assert 300+5*offset < 3*depth
    assert 2*offset+10 < r
    # Product bounds JU < 7 S^2 and Ju < 4 S / 5 in the large-u case.
    assert Fraction(399, 100)**2 * 7 > 96
    assert 4-Fraction(1, 16)-Fraction(1, 100) > Fraction(39, 10)
    assert Fraction(399, 100)**2 * Fraction(39, 10) * Fraction(4, 5) > 48
    # Bounds for |UM-3su^2|, |epsilon|, and the quadratic residual.
    assert 3*16*65+Fraction(65, 2)+3*16**2 < 2**14
    assert 50*2**21 < 2**28
    assert 3*16+1+3*16**2 < 2**10
    assert 2**21*15*2**10+2**21+2**10 < 2**40
    assert 31+40+2*56 < 300
    assert 9*16**2 < 2**12 and 31+40+12 == 83 < 100
    print("S exponent", depth, "offset exponent", offset, "residual slack bits",
          5*depth-9*offset-83)


def inverse_pair(depth, c, s, j):
    """Start with an actual inverse, allowing unrestricted h to test nonzero terms."""
    scale = 1 << depth
    q = scale**3 >> 21
    w = q**4//2
    a = c+q*(4*scale*j-2*s)
    b = pow(a, -1, w)
    h, remainder = divmod(a*b-1, w)
    assert not remainder and 0 < a < b
    y, remainder = divmod(b-c-2*s*q, 4*q*scale)
    assert not remainder
    total, remainder = divmod((j+y)*scale, q)
    assert not remainder and total == (a+b-2*c)//(4*q*q)
    u, remainder = divmod(total-c*s*s, 4*scale)
    assert not remainder
    k, remainder = divmod(c*u+s*j, scale)
    assert not remainder and (j*j-k) % (scale >> 22) == 0
    modulus = scale//COUNT
    m_value = h*modulus-4*j*u-c*k*s
    assert j*total == h*scale*modulus-m_value*scale-s*u
    assert (m_value-3*c*k*s) % modulus == 0
    assert (s*m_value-3*c*u*u) % modulus == 0
    assert (total*m_value-3*s*u*u) % modulus == 0
    assert 2*scale**3*m_value == -6*s*u*scale**2-c*s**3*scale+2**22*(k-j*j)

    z = Fraction(s*m_value-3*c*u*u, s*scale)
    v = z*COUNT*s
    assert v.denominator == 1
    v = int(v)
    assert k*total == c*u*u+modulus*(h*s-v)
    x = Fraction(j*total, scale**2)
    epsilon = Fraction(s*u, scale**2)+Fraction(3*c*u*u, s*scale)
    assert Fraction(h, COUNT)-z == x+epsilon
    residual = 2**21*(Fraction(h, COUNT)-z)**2+total**2*z
    expansion = 2**21*epsilon*(2*x+epsilon)+total**2*(
        Fraction(2**21*k, scale**4)-Fraction(3*s*u, scale**2)
        -Fraction(c*s**3, 2*scale**3)-Fraction(3*c*u*u, s*scale))
    assert residual == expansion
    assert residual*2**31*s*s == (h*s-v)**2+32*total**2*v*s
    assert ((b-a)//(2*q))**2 == (8*total**2-h)*q*q//2+4*c*total
    return u, h, residual, (s*m_value+3*c*u*u) % modulus


def check_divisibility():
    """Exercise just the modular hypotheses of the large-U divisibility step."""
    scale = 1 << 113
    cases = 0
    for c in (-1, 1):
        for ell in (0, 1, 7, 23):
            for odd in (101, 8191, 1_048_573):
                for extra in (0, 3):
                    s = 5 << ell
                    u = odd << (ell+extra)
                    odd_part = 3*odd**3
                    total = odd_part << (2*ell)
                    v, remainder = divmod(-12*c*COUNT*u**3, total)
                    assert not remainder
                    # Choose h to make c u^2 + (S/T)(hs-V) a multiple of U.
                    h = (v-c*u*u*pow(scale//COUNT, -1, odd_part))*pow(s, -1, odd_part)
                    h %= odd_part
                    assert (c*u*u+(scale//COUNT)*(h*s-v)) % total == 0
                    assert 3*u*(h*s-v) % total == 0
                    integer = (h*s-v)**2+32*total**2*v*s
                    assert 9*u*u*integer % (total*total) == 0
                    cases += 1
    print("Modular divisibility cases", cases)


def check_inverses():
    unrestricted = sign_checks = planted = negative = 0
    for depth in (31, 43, 67, 113):
        scale = 1 << depth
        q = scale**3 >> 21
        edge = 1 << ((depth+1)//2)
        for c in (-1, 1):
            for sign in (-1, 1):
                for size in (edge+1, 2*edge-3, 3*edge+5, 7*edge):
                    for j in (1, 3, scale//5, scale+1):
                        u, _, residual, opposite = inverse_pair(depth, c, sign*size, j)
                        assert u > 0 and residual
                        unrestricted += 1
                        sign_checks += bool(opposite)
        for s in (1, 2, 5, 70):
            j = q*s*s//(2*scale)
            u, h, residual, _ = inverse_pair(depth, 1, s, j)
            assert u == 0 and h == 8*s**4 and not residual
            planted += 1
            # Re-index the same pair outside the offset range to exercise negative u.
            u, h, _, _ = inverse_pair(depth, 1, s+2*scale, j+1)
            assert u == -s-scale and h == 8*s**4
            negative += 1
    assert sign_checks > 0
    print("Unrestricted pairs", unrestricted, "distinguishing the sign", sign_checks)
    print("Quartic pairs", planted, "negative-u representations", negative)


if __name__ == "__main__":
    start = process_time()
    check_bounds()
    check_inverses()
    check_divisibility()
    print("CPU seconds", round(process_time()-start, 3))
