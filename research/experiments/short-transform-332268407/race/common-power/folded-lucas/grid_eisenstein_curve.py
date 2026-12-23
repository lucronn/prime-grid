"""Reduced point certificates and operation counts for two Eisenstein grids."""
from collections import Counter
from math import ceil, gcd, lcm, log2, prod
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import mpz

from grid_eisenstein_monomial import M, YEAR, four, parameters
from grid_eisenstein_wheel import M as WHEEL_M, build


def double(point, modulus):
    """x(2P) in homogeneous coordinates on D y² = 4x³ + 1."""
    x, w = point
    x3 = x*x % modulus * x % modulus
    w3 = w*w % modulus * w % modulus
    return x*(x3-2*w3) % modulus, w*(4*x3+w3) % modulus


def adjacent_sum(left, right, t, modulus):
    """The difference of the points has known finite x-coordinate t."""
    x, w = left
    y, v = right
    left_cross = x*v % modulus
    right_cross = y*w % modulus
    top = x*y % modulus
    base = w*v % modulus
    den = (left_cross-right_cross)**2 % modulus
    return (2*top*(left_cross+right_cross)+base*base-t*den) % modulus, den


def cubics(x, w, modulus):
    """Compute xw and x³+w³ using three products, including one square."""
    pair = x*w % modulus
    total = x+w
    cubic = total*(total*total % modulus - 3*pair) % modulus
    return pair, cubic


def batch(modulus, cofactor, m, t):
    """Return x([ZA/3]P) and the product of detected prime labels."""
    low = t, 1
    high = double(low, modulus)
    for bit in bin(cofactor)[3:]:
        joined = adjacent_sum(low, high, t, modulus)
        if bit == '0':
            low, high = double(low, modulus), joined
        else:
            low, high = joined, double(high, modulus)
    x, w = low
    # Two iterations give x(3P) and work at infinity.
    for _ in range(2*(m-1)):
        pair, cubic = cubics(x, w, modulus)
        x, w = -cubic % modulus, 3*x*pair % modulus
    _, cubic = cubics(x, w, modulus)
    return (x, w), gcd(modulus, x*cubic)


def add(P, Q, p):
    """Independent affine reference on Y² = X³ + 16D³ over a prime field."""
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u:
        if (y+v) % p == 0:
            return None
        a, b = 3*x*x, 2*y
    else:
        a, b = y-v, x-u
    slope = a*pow(b, -1, p) % p
    z = (slope*slope-x-u) % p
    return z, (slope*(x-z)-y) % p


def reference(p, scalar, t, measured):
    D = 4*t**3+1
    assert pow(D, (p-1)//2, p) == 1
    P = 4*D*t, 4*D*D
    Q = None
    for bit in bin(scalar//3)[2:]:
        Q = add(Q, Q, p)
        if bit == '1':
            Q = add(Q, P, p)
    assert add(Q, add(Q, Q, p), p) is None
    x, w = measured
    if Q is None:
        assert w % p == 0 and x % p != 0
        return "zero"
    X, Y = Q
    assert (Y*Y-X**3-16*D**3) % p == 0
    assert w % p != 0 and (X*w-4*D*x) % p == 0
    if X == 0:
        return "eigen"
    assert (X**3+64*D**3) % p == 0
    return "full"


def controls(factor):
    hist = Counter()
    batches = 0
    examples = {}
    for s in (13, 19):
        points = four(7, s)
        A = lcm(5*11, *(a*d for a, _, d in points))
        K = A*A*factor
        first = ceil((2*log2(K)+7)/log2(3))
        for m in range(first, first+100):
            U = 3**m
            Z = K*U
            assert U > 64*K*K and gcd(6, K) == 1
            labels = [1+Z*(Z+1)*a*a//d for a, b, d in points]
            assert all(n % 165 == 1 and n < 5*Z*Z for n in labels)
            modulus = prod(map(mpz, labels))
            primes = [p for p in labels if fmpz(p).is_prime()]
            statuses = {p: [] for p in primes}
            for t in (1, 2):
                measured, result = batch(modulus, K*A, m, t)
                expected = 1
                for p in primes:
                    status = reference(mpz(p), Z*A, t, measured)
                    statuses[p].append(status)
                    if status != "zero":
                        expected *= p
                assert result == expected
            for p, states in statuses.items():
                key = tuple(states)
                hist[key] += 1
                examples.setdefault(key, (s, A, m, points[labels.index(p)]))
            batches += 1
    print("F, batches, labels, prime labels", factor, batches, 4*batches, sum(hist.values()))
    print("States for x=1 and x=2", dict(hist))
    for key, value in examples.items():
        if key[0] == "zero":
            print(key, "s, A, m, (a,b,d)", value)
    return hist


def costs(A, K, m, count):
    assert A % 55 == 0 and K % (A*A) == 0 and gcd(K, 6) == 1
    with ctx.workprec(128):
        log_u = m*arb(3).log()
        log_z = log_u+arb(int(K)).log()
        assert log_u > 2*arb(int(K)).log()+arb(64).log()
        log_e = (2*arb(A).log()+2*log_z-arb(3).log())/arb(2).log()
        # The omitted log2(1+1/Z) is positive and below 2^-100.
        lower = log_e.floor().unique_fmpz()
        assert log_e+arb(2)**-100 < lower+1
    prefix = (K*A).bit_length()-1
    products = 13*prefix + 8*(m-1) + 4
    bits = 332_192_806*count - 1_028_988_264_776
    squares = int(lower)+1  # Include the square in the final gcd.
    print("m, prefix bits, power squares, point products, ratio",
          m, prefix+1, squares, products, products/squares)
    print("Labels, TB, one-write years for power and one point", count, bits/8e12,
          *(steps*bits/(8*320e9*YEAR) for steps in (squares, products)))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    hist = controls(1)+controls(103)
    hits = [sum(n for key, n in hist.items() if key[i] != "zero") for i in (0, 1)]
    either = hist.total()-hist["zero", "zero"]
    assert hits == [20, 25] and either == 29 and hist.total() == 30
    print("Hits by x=1, x=2, either, prime labels", *hits, either, hist.total())
    print("Controls CPU seconds", process_time()-start)
    _, A = parameters()
    costs(A, A*A, M, 7_603_006)
    F, _, _ = build()
    costs(A, F*A*A, WHEEL_M, 4_941_823)
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
