"""Seventh-root trace criterion, an independent ring power, and path prices."""

from collections import Counter
from fractions import Fraction as F

from structure import primes_through


def constant(D, P):
    base = D*(P//7)
    u = pow(4*base, -1, 7)
    if u % 2 == 0:
        u += 7
    return 1+4*base*u


def trace(a, K, N, x):
    left, right = x, (x*x-2) % N
    for digit in bin(K)[3:]:
        middle = (left*right-x) % N
        if digit == "0":
            left, right = (left*left-2) % N, middle
        else:
            left, right = middle, (right*right-2) % N
    for _ in range(2):
        left = (left*left-2) % N
    for _ in range(a-1):
        left = left*((left*left-3) % N) % N
    return left


def replay(a, K, N):
    # Use the opposite input sign and compose the odd powers in reverse order.
    x = (4*N+13)//7
    for _ in range(a-1):
        x = (x*x % N-3)*x % N
    pair = [x, (x*x-2) % N]
    for k in reversed(range(K.bit_length()-1)):
        side = (K >> k) & 1
        new = [(pair[0]*pair[1]-x) % N]*2
        new[side] = (pair[side]**2-2) % N
        pair = new
    return (pow((pair[0]**2-2) % N, 2, N)-2) % N


def ring_power(N):
    def multiply(left, right):
        x, y = left
        u, v = right
        return (x*u-y*v) % N, (x*v+y*u-y*v) % N

    inverse = pow(7, -1, N)
    base = (-5*inverse % N, 3*inverse % N)
    result = (1, 0)
    exponent = (N-1)//3
    while exponent:
        if exponent % 2:
            result = multiply(result, base)
        exponent //= 2
        base = multiply(base, base)
    return result


def controls():
    primes = primes_through(3**11)

    def trial(N):
        for p in primes:
            if p*p > N:
                return True
            if N % p == 0:
                return False
        return True  # every possible least divisor was checked

    stats = Counter()
    for P in (35, 385):
        for a in range(5, 12):
            D = 3**a
            C = constant(D, P)
            assert C % 8 == 5 and C % (D*(P//7)) == 1 and C % 7 == 2
            for N in range(C, D*D, 8*D*P):
                K = (N-1)//(4*D)
                assert K % 2 and N == 1+4*D*K
                prime = trial(N)
                result = trace(a, K, N, (3*N-13)//7)
                u, v = ring_power(N)
                assert result == replay(a, K, N) == (2*u-v) % N
                assert prime == (result == N-1) == ((u, v) == (0, 1))
                stats["inputs"] += 1
                stats["primes"] += prime
                stats["extra-three primes"] += prime and K % 3 == 0
                stats["base-two misses"] += prime and pow(2, (N-1)//3, N) == 1
            for N in range(1+4*D*P, D*D, 8*D*P):
                if trial(N):
                    K = (N-1)//(4*D)
                    assert trace(a, K, N, (6*N-13)//7) == 2
                    stats["old residue prime misses"] += 1
    assert all(stats[key] for key in ("extra-three primes", "base-two misses",
                                      "old residue prime misses"))
    print("Trial and ring checks", dict(stats))


def log_bounds(x):
    t = (x-1)/(x+1)
    lo = sum(2*t**i/i for i in range(1, 80, 2))
    return lo, lo+2*t**81/(81*(1-t*t))


def prices():
    a, b = 104_795_164, 166_096_404
    l2, u2 = log_bounds(F(2))
    l3, u3 = log_bounds(F(3))
    _, u54 = log_bounds(F(5, 4))
    assert 2*a*l3-u2 > 99_999_999*(3*u2+u54)
    assert a*u3 < (b+2)*l2
    squares, products = a+b+1, a+b-2
    print("Square and product caps", squares, products)
    for ratio in (1, F(3, 2), 2):
        path = (squares+ratio*products)*F(".0066899224")/86400
        print("Product ratio, path days, days after two paths and reserve",
              ratio, float(path), float(290-2*path))


if __name__ == "__main__":
    controls()
    prices()
