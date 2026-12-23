"""Opposite CM twist. Produce a point and check its dyadic order independently."""
from math import gcd
from time import process_time

from flint import ctx, fmpz

from grid_pell_ladder import CURVE_A, CURVE_B
from grid_pell_six import FIRST, S, WIDTH, value


def curve(x):
    return x**3+CURVE_A*x+CURVE_B


def inverse(x, n):
    if gcd(x, n) != 1:
        raise ValueError("Nonunit denominator")
    return pow(x, -1, n)


def order_bits(s, largest):
    """Choose k so 2^(s+1-k) exceeds 64 times |2^k u sqrt(-11)|^6."""
    bound_bits = (64*11**3*largest**6).bit_length()
    shift = (s+1-bound_bits)//7
    assert shift >= 0
    return s+1-shift


def verify(n, g, certificate):
    """Montgomery x-only checker. The caller fixes n and g from s and u."""
    root, scale, x = certificate
    if curve(root) % n or gcd(scale, n) != 1:
        return False
    if (scale*scale-3*root*root-CURVE_A) % n:
        return False
    a24 = (3*root+2*scale)*inverse(4*scale, n) % n
    z = 1
    for _ in range(g-1):
        plus = (x+z)**2 % n
        minus = (x-z)**2 % n
        diff = plus-minus
        x = plus*minus % n
        z = diff*(minus+a24*diff % n) % n
    return x == 0 and gcd(z, n) == 1


def check_affine(n, g, certificate):
    """Recompute accepted examples by ordinary affine doubling on the short curve."""
    n = int(n)
    root, scale, normalized = map(int, certificate)
    x = (root+scale*normalized) % n
    for _ in range(g-1):
        x = ((3*x*x+CURVE_A)**2*pow(4*curve(x), -1, n)-2*x) % n
    assert x == root and not curve(x) % n


def lambda_point(x, delta, n):
    """Apply lambda via the degree-three map from the CM ladder."""
    r = 30*(11-delta) % n
    if x == r:
        return None
    t = 2*(3*r*r+CURVE_A) % n
    v = 4*curve(r) % n
    offset = inverse(x-r, n)
    inv = 2*inverse(1+delta, n) % n
    left = (x+t*offset+v*offset**2)*inv**2 % n
    top = (1-t*offset**2-2*v*offset**3)*inv**3 % n
    return left, top


def raw_witness(b, u, x, n):
    """Produce [(pi+1)/2^(s+1)]P. Store y/sqrt(D) for affine point operations."""
    twist = curve(x) % n

    def add(p, q):
        if p is None:
            return q
        if q is None:
            return p
        left, top = p
        right, bottom = q
        if left == right:
            if (top+bottom) % n == 0:
                return None
            slope = (3*left**2+CURVE_A)*inverse(2*top*twist, n) % n
        else:
            slope = (top-bottom)*inverse(left-right, n) % n
        out = (twist*slope**2-left-right) % n
        return out, (slope*(left-out)-top) % n

    def multiply(p, k):
        result = p
        for digit in bin(k)[3:]:
            result = add(result, result)
            if digit == "1":
                result = add(result, p)
        return result

    a = 22*b*b
    delta = 22*b*(2*a-1)*(a+1) % n
    image = lambda_point(x, delta, n)
    q = add(add(image, image), (x, n-1))
    if q is None:
        return None
    assert (curve(q[0])-twist*q[1]**2) % n == 0
    middle = add((x, 1), multiply(q, b))
    result = add(multiply(middle, 22*b), (q[0], -q[1] % n))
    return multiply(result, u)


def produce(s, u, n, g):
    b = u << s
    a = 22*b*b
    r0 = 30*(4+12*a-6*a*a) % n
    for x in range(64):
        if fmpz(curve(x)).jacobi(n) == -1 and fmpz(x-r0).jacobi(n) == 1:
            break
    else:
        return None, None
    raw = raw_witness(b, u, x, n)
    if raw is None:
        return x, None
    left, z = raw[0], 1
    address = None
    for j in range(s+1):
        if j == s+1-g:
            address = left*inverse(z, n) % n
        if j == s-1:
            quarter = left*inverse(z, n) % n
        if j == s:
            root = left*inverse(z, n) % n
            scale = (quarter-root) % n
            return x, (root, scale, (address-root)*inverse(scale, n) % n)
        xx = left*left % n
        zz = z*z % n
        xz = left*z % n
        left = ((xx-CURVE_A*zz)**2-8*CURVE_B*xz*zz) % n
        z = 4*(xz*(xx+CURVE_A*zz)+CURVE_B*zz*zz) % n


def reduced(s, count):
    g = order_bits(s, 1+10*(count-1))
    labels = [(u, fmpz(value(u << s))) for u in range(1, 10*count, 10)]
    accepted = []
    skipped = 0
    started = process_time()
    for u, n in labels:
        try:
            seed, certificate = produce(s, u, n, g)
        except (ValueError, ZeroDivisionError):
            continue
        if seed is None:
            skipped += 1
        if certificate and verify(n, g, certificate):
            accepted.append((u, seed, n, certificate))
    elapsed = process_time()-started
    started = process_time()
    direct = [u for u, n in labels if pow(fmpz(5), (n-1)//2, n) == n-1]
    direct_time = process_time()-started
    positives = [(u, seed) for u, seed, _, _ in accepted]
    assert [u for u, _ in positives] == direct
    assert direct == [u for u, n in labels if n.is_prime()]
    for _, _, n, certificate in accepted:
        root, scale, _ = certificate
        check_affine(n, g, certificate)
        assert not verify(n, g-1, certificate)
        assert not verify(n, g, (root, scale, 0))
    print("s, count, g, skipped, prime (u, seed), CM ms, Euler ms",
          s, count, g, skipped, positives, 1000*elapsed, 1000*direct_time)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    g = order_bits(S, FIRST+10*(WIDTH-1))
    print("g, shift, verifier products", g, S+1-g, 5*(g-1))
    for s in (100, 128):
        reduced(s, 256)
