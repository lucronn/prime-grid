"""Compact binary multiplier, quotient-digit controls and a Fourier check."""
from cmath import exp, pi
from fractions import Fraction
from math import gcd, isqrt, lcm

M = 125_000_000
S = 332_192_946
WIDTH = 32
Q = 1 << 96
DEPTH = 1 << 46


def target():
    # No prize-scale integer is formed. All bounds use rational arithmetic.
    assert S - 332_192_839 == 107 and S - 332_192_882 == 64
    assert M - (WIDTH + 1) - 96 > 107
    log2_upper = Fraction(694, 1000)
    assert 3 + 96*log2_upper < 70
    population = (Fraction(Q, 96) - Fraction(125506, 100000)*Fraction(Q//2, 95))/log2_upper
    assert population > 4*10**26
    divisors = (S + 96)//95
    bias = 70*(Fraction(70*divisors, 4*10**26) + Fraction(1, 1 << 65)) + Fraction(2, Q//2 - 1)
    delta = Fraction(1, 1 << WIDTH)
    padding = delta/128
    loss = 1/(2*DEPTH*padding)
    assert loss == Fraction(1, 256)
    error = 2*(delta + padding)*(1 + 2*DEPTH*bias)/(1 - loss)
    assert error*6_000_000 < Fraction(284464, 10**8)
    assert error*8_994_752 < Fraction(426447, 10**8)
    print("Divisor cap, minimum prime population", divisors, int(population))
    print("Bias, per composite, six million, entire family",
          *(float(v) for v in (bias, error, error*6_000_000, error*8_994_752)))


def reference(u, q, scale, m, width):
    """Common reference without expanding floor(2^scale u/q)."""
    residue = u*pow(2, scale - m, q) % q
    return (residue << width)//q


def prime(n):
    return n > 1 and all(n % p for p in range(2, isqrt(n) + 1))


def word(t, n, skip, width):
    # True long division, only on small instances.
    return ((t << (skip + width))//n) % (1 << width)


def character(num, den):
    return exp(2j*pi*((num % den)/den))


def kernel(num, den, q):
    """D_q(num/den) by its normalized exponential sum."""
    return sum(character(num*j, den*q) for j in range(q))/q


def transform(n, c, scale, q):
    # Check both sides with an exact centered numerator, reducing before exp.
    radius = q//2
    r = 1 << scale
    for freq in range(1, 17):
        a = (freq*c + n//2) % n - n//2
        assert 0 < 2*abs(a) < n
        lhs = sum(character(a*(r*u//q), n) for u in range(q))/q
        rhs = 0j
        for j in range(-radius, radius + 1):
            x = a + j*n
            first = kernel(-x, n, q)
            second = kernel(r*x, n, q)
            weight = 1 if j == 0 else 1/(2*abs(j) - 1)
            assert abs(first) <= weight + 1e-12
            nearest = q*round(Fraction(r*x, n*q))
            distance = abs(r*x - nearest*n)
            assert abs(second) <= min(1, n/(2*distance)) + 1e-12
            rhs += first*second
        assert abs(lhs - rhs) < 1e-11


def check(m, x, slopes, scale, width, q_bits):
    """Exhaust all multipliers in a small prime interval and both digit paths."""
    base = 1 << m
    w = 1 + (base//4)*x
    exponent = (base//4)*x*w*lcm(*(u for u, _ in slopes))**2
    skip = exponent - m
    numbers = []
    for u, s in slopes:
        norm = u*u + 4*s*s
        assert w % norm == 0 and gcd(u, s) == 1 and norm + (u*x)**2 < base//2
        h = u*u*x*(w//norm)
        n = 1 + base*h
        assert gcd(pow(2, exponent, n) + 1, n) == (n if prime(n) else 1)
        numbers.append(n)
    r = 1 << scale
    step = base >> (width + 1)
    guard = (r + min(numbers) - 1)//min(numbers)
    q_list = [q for q in range(1 << (q_bits - 1), 1 << q_bits) if prime(q)]
    assert step//max(q_list) >= guard
    for n in numbers:
        actual = prime(n)
        h = (n - 1)//base
        c = pow(2, skip, n) - h
        draws = direct = split = borrows = 0
        for q in q_list:
            if not actual:
                transform(n, c, scale, q)
            for u in range(1, q):
                draws += 1
                t, tail = divmod(r*u, q)
                assert t % step >= guard and t % n
                for b in (width, width + 1):
                    ref = reference(u, q, scale, m, b)
                    assert ref == word(t, base, 0, b) == word(t*h, n, 0, b)
                target = word(t, n, skip, width + 1)
                hit = target//2 == ref//2
                first = word(u, q*n, skip + scale, width + 1)
                second = word(tail, q*n, skip, width + 1)
                mask = (1 << (width + 1)) - 1
                diff = (first - second) & mask
                borrow = (diff - target) & mask
                assert borrow in (0, 1)
                accepted = ((diff - ref) & mask) in (0, 1)
                if actual:
                    assert hit and accepted and target == ref
                elif hit or accepted:
                    residue = t*c % n
                    assert 0 < min(residue, n - residue)*(1 << width) < n
                borrows += borrow
                direct += hit
                split += accepted
        print("n, prime, draws, direct, split, borrows", n, actual, draws, direct, split, borrows)
        assert 0 < borrows < draws


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    target()
    check(8, 1, [(1, 1), (3, 1)], 11, 3, 4)
    check(9, 13, [(1, 1), (1, 3)], 18, 3, 5)
    q = (175 << 88) + 1
    u = 31_415_926_535_897_932_384_626_433_832
    assert Q//2 < q < Q and 0 < u < q
    assert pow(3, (q - 1)//2, q) == q - 1  # Proth certificate
    print("Full-scale sample q, U, tail, reference",
          q, u, u*pow(2, S, q) % q, reference(u, q, S, M, WIDTH))
