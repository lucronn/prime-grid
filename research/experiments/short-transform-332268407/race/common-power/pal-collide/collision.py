"""Second-root identity and full factor formula for the +- prefix."""

import importlib.util
from math import gcd
from pathlib import Path
from flint import fmpz_poly


def verify_polynomials(parity):
    """Work with homogeneous pairs (1,z) and verify every coefficient."""
    z = fmpz_poly([0, 1])
    A = 1+7*z*z
    L = 2-14*z*z
    U = 4*z
    if parity:
        L, U = (L-7*U)//2, (L+U)//2
    Y = (1 << parity)*A*A
    k_u = (11*L*U-L*L+2*Y)//2
    k_l = (11*(L*L-2*Y)+7*L*U)//2
    e = (-1)**parity
    M = 32*Y-e*k_u
    V = 8*A*(L+(5 if parity else -3)*U)
    x = k_l-32*Y
    assert 7*(M+V)*(M-V) == 49*128*Y**2-x**2

    # 7C, 14d, 14c, 7D of the signed terminal vector.
    C = (-8 if not parity else 24)*A-3*L-7*U
    d = 2*(12 if not parity else -8)*A-5*L+7*U
    c = 2*(-8 if not parity else 24)*A+L+21*U
    D = (12 if not parity else -8)*A+L-7*U
    a = 2*C*56*Y-x*d
    b = c*56*Y-2*x*D
    for s in [1, -1]:
        denom = 7 if s == 1 else 1
        factor, remainder = divmod(M+s*V, fmpz_poly([denom]))
        assert not remainder
        quotient, remainder = divmod(a*k_u-s*e*b*32*Y, 98*factor)
        assert not remainder and quotient.degree() <= 6


def sequence(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, b-2*a
    return a


def formulas(j):
    k = 2*j+5
    Y = 1 << j
    M = 32*Y-(-1)**j*sequence(k)
    V = 16*(-1)**j*(1 << (j//2))*sequence(j+2+(j % 2))
    assert (M+V) % 7 == 0
    return (M+V)//7, M-V


def decoder():
    path = Path(__file__).resolve().parents[1]/"pal-isolate"/"check.py"
    spec = importlib.util.spec_from_file_location("decoder", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main():
    for parity in range(2):
        verify_polynomials(parity)
    words = decoder()
    recovered = []
    for j in range(256):
        word = (1, -1)+(1,)*j
        x, n, g, root = words.extract(word)
        assert g == 1
        a, b = formulas(j)
        assert a*b == n and min(a, b) > 1
        t = x*pow(8 << j, -1, n) % n
        k_u = sequence(2*j+5)
        other = (2-t)*k_u*pow(32 << j, -1, n) % n
        assert (other*other+2-t) % n == 0
        assert gcd(n, root-(-1)**j*other) == a
        assert gcd(n, root+(-1)**j*other) == b
        partner = (-1, 1) if not j else (-1, -1)+(1,)*(j-1)+(-1,)
        x2, n2, g2, root2 = words.extract(partner)
        assert (x2, n2, g2) == (x, n, 1) and root2 in (other, n-other)
        if j < 12:
            alternative = words.invert(j+2, x, 1, other)
            assert alternative == partner
            recovered.append("".join("+" if s == 1 else "-" for s in alternative))
    print("Both polynomial identities, 256 factorizations, 12 alternative words")
    print(recovered)


if __name__ == "__main__":
    main()
