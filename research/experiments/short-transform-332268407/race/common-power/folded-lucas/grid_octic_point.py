"""Verify an abscissa-only j=0 certificate for the octic Prime Grid family."""
from collections import Counter
from math import gcd
from time import process_time

from flint import ctx, fmpz, fmpz_poly

from grid_octic import FIRST, LAST, R, value

H = 55_365_472


def endpoint(n, shifted, steps):
    """Return X:Z for x+1, using four products per doubling."""
    x, z = shifted % n, 1
    for _ in range(steps):
        u = x*z % n
        v = (x-z)*(x-3*z) % n
        z = 4*u*(v+u) % n
        x = (v*(v+4*u)+z) % n
    return x, z


def terminal_check(n, h, shifted):
    """This terminal condition requires the family and height checks for soundness."""
    x, z = endpoint(n, shifted, h-1)
    return x == 0 and gcd(z, n) == 1


def parameters(r, v, h):
    """Construct small controls with the same sufficient inequalities as the grid."""
    t = v << r
    g = 1 << h
    assert r >= 4 and r % 2 == 0 and v > 0 and v % 2 and t % 7 == 4
    assert 4 <= h <= 2*r+2 and 2*h <= 3*r
    assert 12*t**4 < (g-1)**2*(g-2) and 16*t*t < g*g
    a, b = t*(2-t), 1-2*t*t
    real, imag = a*a+b*b, a*a
    n = value(t)
    assert n == real*real+3*imag*imag and gcd(real, imag) == 1
    assert n % 3 == 1 and n % 7 == 5 and n % 4 == 1
    assert n-1 == 2*t**3*(14*t**5-32*t**4+44*t**3-48*t*t+29*t-4)
    assert n < 36*t**8
    return n, real, imag


def verify(r, v, h, shifted):
    """Verify a supplied residue on a checked member of the octic family."""
    if not __debug__:
        raise RuntimeError("Enable the parameter assertions")
    n, _, _ = parameters(r, v, h)
    return terminal_check(n, h, shifted)


def full_parameters():
    """Check the full exponent and coefficient bounds without building large integers."""
    assert R % 6 == 0 and H == 4*R//3+40
    assert (1 << 27) <= FIRST < LAST < 1 << 29
    assert FIRST % 14 == LAST % 14 == 11 and pow(2, R, 7) == 1
    assert 4 <= H <= 2*R+2 and 2*H <= 3*R
    # For t < 2^(R+29), 12t^4 < (3/4)G^3 and 16t² < G².
    assert 4*(R+29)+4 == 3*H
    assert 4*15**2*14 > 3*16**3
    assert 4+2*(R+29) < 2*H

    t = fmpz_poly([0, 1])
    a, b = t*(2-t), 1-2*t*t
    real, imag = a*a+b*b, a*a
    assert real-1 == t**3*(5*t-4) and imag == t*t*(t-2)**2
    # Discriminant of the two possible Eisenstein factors after removing 4t²δ.
    assert -48*t**4-4*(real-1) == 4*t**3*(4-17*t)
    assert -4*(imag-4*t*t) == 4*t**3*(4-t)
    assert 36*t**8-value(t) == fmpz_poly([-1, 0, 0, 8, -58, 96, -88, 64, 8])
    print("Full h, supplied-residue products, full-prefix tail doublings",
          H, 4*(H-1), 2*R+1)


def add(left, right, p):
    """Affine group law on Y²=X³+d³ for the small prime controls."""
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u:
        if (y+v) % p == 0:
            return None
        slope = 3*x*x*pow(2*y, -1, p) % p
    else:
        slope = (v-y)*pow(u-x, -1, p) % p
    new_x = (slope*slope-x-u) % p
    return new_x, (slope*(x-new_x)-y) % p


def scale(point, scalar, p):
    result = None
    for bit in bin(scalar)[2:]:
        result = add(result, result, p)
        if bit == '1':
            result = add(result, point, p)
    return result


def rotate(point, omega, p):
    if point is None:
        return None
    x, y = point
    return omega*x % p, y


def seed(p, sign):
    """A sufficient Jacobi condition for a point outside twice the group."""
    if sign == -1:
        candidates = (3,)
    else:
        candidates = range(1, p)
    for x in candidates:
        if fmpz(x**3+1).jacobi(p) == sign and fmpz(x+1).jacobi(p) == -sign:
            return x
    raise AssertionError("No generator found")


def witness(r, v, h, p, real, imag):
    """Construct the CM cofactor, compare with the ordinary scalar and check endpoints."""
    t = v << r
    sign = 1 if real % 3 == 1 else -1
    delta = -real*pow(imag, -1, p) % p
    omega = (delta-1)*pow(2, -1, p) % p
    assert (omega*omega+omega+1) % p == 0
    x = seed(p, sign)
    d = x**3+1
    point = (d*x % p, d*d % p)
    assert (point[1]**2-point[0]**3-d**3) % p == 0
    assert int(fmpz(d*(x+1)).jacobi(p)) == -1

    a = 2*r+2
    top = 3*t*t//2-2*t+1
    bottom = t*t//2-2*t+2
    assert (v*v*top << a) == real-1+imag
    assert (v*v*bottom << a) == 2*imag
    base = scale(point, v*v, p)
    result = add(scale(base, top, p), rotate(scale(base, bottom, p), omega, p), p)
    assert result is not None
    # Check the cofactor identity via theta times its conjugate and via group order.
    norm = (real-1)**2+3*imag**2
    assert norm == p+1-2*real
    odd = norm >> (2*a)
    assert odd % 2 and (odd << (2*a)) == norm
    assert odd == v**4*(top*top-top*bottom+bottom*bottom)
    check = add(scale(result, v*v*top, p),
                rotate(scale(result, v*v*bottom, p), omega**2, p), p)
    assert check == scale(point, odd, p)

    checkpoint = scale(result, 1 << (a-h), p)
    terminal = scale(checkpoint, 1 << (h-1), p)
    assert terminal is not None and terminal[1] == 0
    unit = -d*pow(terminal[0], -1, p) % p
    assert unit in (1, omega, omega*omega % p)
    shifted = (1+checkpoint[0]*unit*pow(d, -1, p)) % p
    assert verify(r, v, h, shifted)
    assert not terminal_check(p, h+1, shifted)
    assert not terminal_check(p, h-1, shifted)
    return sign, x, shifted


def controls():
    counts = Counter()
    first = {}
    for r in range(42, 115, 6):
        for v in range(11, 1512, 14):
            h = (4*(r+v.bit_length())+6)//3
            if 2*h > 3*r:
                continue
            n, real, imag = parameters(r, v, h)
            prime = bool(fmpz(n).is_prime())
            assert prime == (pow(7, (n-1)//2, n) == n-1)
            counts["labels"] += 1
            if prime:
                sign, x, result = witness(r, v, h, n, real, imag)
                counts[sign] += 1
                first.setdefault(sign, (r, v, h, n.bit_length(), x, result))
            else:
                for shifted in (0, 1, 2, 4, n-1, real, imag):
                    assert not terminal_check(n, h, shifted)
                    counts["bad witnesses"] += 1
    assert counts[1] and counts[-1]
    print("Control results", dict(counts))
    for sign in (1, -1):
        print("First sign, r, v, h, bits, seed, shifted residue", sign, first[sign])


def outside_bounds():
    """A genuine composite accepted by the terminal test at insufficient height."""
    p, q = 193, 8_725_140_179_465_954_168_641
    n = value(11 << 6)
    assert n == p*q and fmpz(p).is_prime() and fmpz(q).is_prime()
    left = int(fmpz(3).sqrtmod(p))
    right = int(fmpz(3).sqrtmod(q))
    shifted = left+p*((right-left)*pow(p, -1, q) % q)
    assert shifted*shifted % n == 3 and terminal_check(n, 2, shifted)
    assert 12*(11 << 6)**4 >= (4-1)**2*(4-2)
    print("Composite at h=2, shifted residue", n, shifted)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    full_parameters()
    controls()
    outside_bounds()
    print("CPU seconds", round(process_time()-start, 3))
