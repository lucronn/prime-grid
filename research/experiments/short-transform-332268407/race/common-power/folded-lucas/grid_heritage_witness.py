"""Signed elliptic doubling and order-P or order-P² checks on quartic labels."""

from math import gcd

import gmpy2 as g
from flint import fmpz

from grid_heritage_supply import H, S
from grid_reuse_construct import affine_mul, check, double_x, produce


def seed_for(v):
    return 4 if v % 5 else 9


def proposal(n, h, v):
    point = produce(n, v*v, seed_for(v))
    for _ in range(2*h):
        point = double_x(point, n)
    return point


def signed_block(n, s, t):
    """Return [2^s](t,1) on d y²=x³-x, d=t³-t, or None outside the chart."""
    square = t*t % n
    z = (square - 1) % n
    d = t*z % n
    if gcd(d, n) != 1:
        return None
    x, w, zz = 2, (square + 1)*z % n, z*z % n
    for _ in range(s):
        ww = w*w % n
        x = (2*x*z % n)*w % n
        z = (2*zz*zz - ww) % n
        zz = z*z % n
        w = (2*ww*ww - zz) % n
    if gcd(x*z, n) != 1:
        return None
    inv = pow(d*x % n, -1, n)
    a = 2*(zz + w)*d*inv**2 % n
    return a, 2*a*z*inv % n


def certificate(n, s, point):
    """Return 1 or 2 for order P or P². Caller validates the quartic parameters."""
    x, z = point
    if gcd(z, n) != 1:
        return 0
    t = x*pow(z, -1, n) % n
    end = signed_block(n, s, t)
    if end is None:
        return 0
    a, b = end
    if a == t and b == 1:
        return 1
    if gcd(a-t, n) != 1:
        return 0
    slope = (b+1)*pow(a-t, -1, n) % n
    next_x = ((t*t-1)*t*slope**2 - a - t) % n
    # A wrong sign here forces [2^s]Q = -Q at a proper prime divisor,
    # contradicting the preceding unit test on a-t.
    x, z = next_x, 1
    for _ in range(s):
        x, z = double_x((x, z), n)
    return 2 if (x-next_x*z) % n == 0 else 0


def prime_control(n, s, h, v, proposed):
    p = 2**s - 1
    seed = seed_for(v)
    d = seed**3 - seed
    assert g.jacobi(d, n) == 1
    q = affine_mul((seed, 1), (v << h)**2, d, n)
    x, z = proposed
    assert (q is None) == (z == 0)
    if q is None:
        assert certificate(n, s, proposed) == 0
        return 0
    assert (q[0]*z - x) % n == 0
    r = affine_mul(q, p, d, n)
    order = 1 if r is None else 2
    assert affine_mul(r, p, d, n) is None
    assert certificate(n, s, proposed) == order
    # Translation by (0,0) sends x to -1/x and introduces order two.
    assert certificate(n, s, (-z, x)) == 0
    assert check(n, s, order, proposed)
    assert signed_block(n, s, q[0]) == affine_mul(
        (q[0], 1), 2**s, (q[0]**3-q[0]) % n, n)
    if r is not None:
        assert certificate(n, s, (r[0], 1)) == 1
        assert certificate(n, s, (-1, r[0])) == 0
        assert check(n, s, 1, (r[0], 1))
    return order


def panel():
    labels = composites = primes = nine = short = 0
    for s in (5, 7, 13, 17, 19, 31, 61):
        p = 2**s - 1
        assert fmpz(p).is_prime()
        for h in (1, 2, 3, 5):
            for v in range(1, 128, 2):
                t = v << h
                if v % 3 == 0 or 4*t*t >= p:
                    continue
                n = g.mpz(t*p)**4 + 1
                point = proposal(n, h, v)
                labels += 1
                if fmpz(int(n)).is_prime():
                    primes += 1
                    nine += seed_for(v) == 9
                    order = prime_control(n, s, h, v, point)
                    assert order
                    short += order == 1
                else:
                    composites += 1
                    for witness in (point, (4, 1), (9, 1)):
                        assert certificate(n, s, witness) == 0
    assert nine and primes > nine
    print(f"{labels=} {composites=} {primes=} {nine=} {short=}")


def extended():
    s, h = 521, 38
    p = 2**s - 1
    assert fmpz(p).is_prime()
    for v in (373, 845, 2509):
        n = g.mpz((v*p) << h)**4 + 1
        # Independent Pocklington proof with the known factor P^4.
        assert p**8 > n and g.powmod(3, n-1, n) == 1
        assert g.gcd(g.powmod(3, (n-1)//p, n)-1, n) == 1
        assert prime_control(n, s, h, v, proposal(n, h, v)) == 2
        print(f"{s=} {h=} {v=} bits={n.bit_length()}")


def sign_control():
    # At an actual divisor, matching the abscissa alone accepts the opposite point.
    s, h, v, q, t = 19, 1, 79, 193, 40
    assert (1 + ((v << h)*(2**s - 1))**4) % q == 0
    assert affine_mul((t, 1), 3, t**3-t, q) is None
    assert signed_block(q, s, t) == (t, q-1)
    assert certificate(q, s, (t, 1)) == 0


def chart_control():
    tests = exceptions = 0
    for q in (17, 41, 73, 89, 97, 193):
        assert fmpz(q).is_prime()
        for t in range(2, q-1):
            point = t, 1
            for s in range(1, 8):
                point = affine_mul(point, 2, t**3-t, q)
                value = signed_block(q, s, t)
                if point is None or point[1] == 0:
                    assert value is None
                    exceptions += 1
                else:
                    assert value == point
                tests += 1
    print(f"chart {tests=} {exceptions=}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    sign_control()
    chart_control()
    panel()
    extended()
    print("Producer bound, mixed verifier, signed verifier, old verifier",
          8*H + 54*4 + 53*6, 10*S, 12*S, 16*S)
