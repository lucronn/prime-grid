"""Exact conductor ceilings and specialization controls for auxiliary roots."""

from fractions import Fraction
from math import comb, isqrt, lcm, prod

DEGREE = 332_192_807
SHIFT = 10_715_897
WIDTH = 31


def prime(n):
    return n == 2 or (n > 2 and n % 2 == 1 and
                      all(n % p for p in range(3, isqrt(n)+1, 2)))


def odd_primes(stop):
    return [p for p in range(3, stop+1, 2) if prime(p)]


def totient(n):
    result = n
    for p in range(2, isqrt(n)+1):
        if n % p:
            continue
        result -= result//p
        while n % p == 0:
            n //= p
    if n > 1:
        result -= result//n
    return result


def smooth_multiplier(limit, support):
    """Largest multiplier with all prime divisors in the selected set."""
    for n in range(limit, 0, -1):
        remainder = n
        for p in support:
            while remainder % p == 0:
                remainder //= p
        if remainder == 1:
            return n
    raise AssertionError("the multiplier 1 always fits")


def ceiling(r):
    """Find the exact optimum for separate extensions of degrees at most 1 or 2."""
    assert r in (1, 2)

    def cost(primes):
        return prod((p-1)//r for p in primes)

    initial = odd_primes(50)
    count = next(k for k in range(len(initial)) if cost(initial[:k+1]) > DEGREE)
    # Shorter supports cannot win if this upper bound is below our construction.
    smaller_bound = 2*r*DEGREE*prod(Fraction(r*p, p-1) for p in initial[:count-1])
    last_limit = r*(DEGREE//cost(initial[:count-1]))+1
    primes = odd_primes(last_limit)

    def supports(start, selected, used):
        left = count-len(selected)
        if not left:
            extra = smooth_multiplier(DEGREE//used, (2,)+selected)
            yield 2*r*prod(selected)*extra, used*extra, selected, extra
            return
        for i in range(start, len(primes)-left+1):
            if used*cost(primes[i:i+left]) > DEGREE:
                break
            p = primes[i]
            yield from supports(i+1, selected+(p,), used*((p-1)//r))

    rows = list(supports(0, (), 1))
    maximum, degree, selected, extra = max(rows)
    assert maximum > smaller_bound
    assert degree == totient(maximum)//(r**(len(selected)+1)) <= DEGREE
    assert selected == tuple(initial[:count])
    return count, last_limit, len(rows), maximum, degree, extra


def trace_polynomial(order, cyclotomics):
    """Return the primitive trace polynomial, with constant coefficient first."""
    # Build the cyclotomic by exact division by all proper divisor polynomials.
    polynomial = [-1]+[0]*(order-1)+[1]
    for d in range(1, order):
        if order % d:
            continue
        divisor = cyclotomics[d]
        length = len(polynomial)-len(divisor)+1
        quotient = [0]*length
        for j in reversed(range(length)):
            quotient[j] = polynomial[j+len(divisor)-1]
            for i, c in enumerate(divisor):
                polynomial[i+j] -= c*quotient[j]
        assert not any(polynomial)
        polynomial = quotient
    cyclotomics[order] = polynomial
    if order < 3:
        return None
    degree = totient(order)//2
    work = polynomial[:]
    coeff = [0]*(degree+1)
    for i in reversed(range(degree+1)):
        coeff[i] = work[degree+i]
        for j in range(i+1):
            work[degree+i-2*j] -= coeff[i]*comb(i, j)
    assert not any(work) and coeff[-1] == 1
    return coeff


def root_order(trace, p):
    """Find the first k with z^k+z^(-k)=2 for z+z^(-1)=trace."""
    previous, current = 2, trace
    for k in range(1, p+2):
        if current == 2:
            return k
        previous, current = current, (trace*current-previous) % p
    raise AssertionError("quadratic roots have order dividing p-1 or p+1")


def evaluate(coeff, x, modulus):
    result = 0
    for c in reversed(coeff):
        result = (result*x+c) % modulus
    return result


def trace_checks():
    cyclotomics = {}
    traces = {}
    for order in range(1, 43):
        coeff = trace_polynomial(order, cyclotomics)
        if order >= 3:
            traces[order] = coeff
    assert traces[8] == [-2, 0, 1]
    checks = 0
    for p in odd_primes(113):
        for t in range(p):
            actual = root_order(t, p)
            for k, coeff in traces.items():
                if k % p:
                    assert (evaluate(coeff, t, p) == 0) == (actual == k)
                    checks += 1
    # Outside the size condition the two signs really can have order eight.
    for h, sign, trace in ((35, 1, 55_563_185_860), (15, -1, 3_534_354_806)):
        n = (h << WIDTH)+sign
        assert prime(n) and root_order(trace, n) == 8
    return checks


def multiply(a, b):
    result = [0]*(len(a)+len(b)-1)
    for i, left in enumerate(a):
        for j, right in enumerate(b):
            result[i+j] += left*right
    return result


def reduction_checks():
    # Multiple nonzero powers of Z^31 are involved, for both signs of F.
    base = [(-1)**i*((1 << 63)+3*i) for i in range(WIDTH)]
    checks = 0
    for h in (3, 17, (1 << 28)-1):
        for sign in (-1, 1):
            polynomial = [1]
            for degree in range(1, 12):
                polynomial = multiply(polynomial, base)
                power = (len(polynomial)-1)//WIDTH
                reduced = [0]*WIDTH
                for i, value in enumerate(polynomial):
                    q, r = divmod(i, WIDTH)
                    reduced[r] += value*(-sign)**q*h**(power-q)
                assert sum(map(abs, reduced)) <= h**power*sum(map(abs, polynomial))
                assert sum(map(abs, reduced)) < 1 << (99*degree)
                for bits in (8, 59, 1024):
                    x = 1 << bits
                    n = h*x**WIDTH+sign
                    left = evaluate(reduced, x, n)
                    right = pow(h, power, n)*pow(evaluate(base, x, n), degree, n)
                    assert left == right % n
                    checks += 1
    return checks


def elliptic_limits():
    isogeny_bound = lcm(*range(1, 20), 21, 25, 27, 37, 43, 67, 163)
    assert isogeny_bound == 60_672_646_927_292_400
    assert 2**37 <= 64*12*DEGREE < 2**38
    base = 4*3*31
    relative = 24
    # A prime outside the base has p-1 dividing the relative exponent.
    primes = {2, 3, 31}
    primes.update(p for p in odd_primes(relative+1) if relative % (p-1) == 0)
    powers = []
    for p in sorted(primes):
        power = p
        while True:
            candidate = power*p
            # These kernels of reduction are cyclic because 4 divides base.
            kernel = totient(lcm(candidate, base))//totient(base)
            if relative % kernel:
                break
            power = candidate
        powers.append(power)
    assert powers == [32, 9, 5, 7, 13, 31]
    conductor = prod(powers)
    assert conductor == 4_062_240
    assert isogeny_bound*conductor == 246_466_853_253_924_278_976_000
    assert (isogeny_bound*conductor).bit_length() == 78
    print("Elliptic conductor and combined bound", conductor, isogeny_bound*conductor)


if __name__ == "__main__":
    assert DEGREE == WIDTH*SHIFT
    assert 3*WIDTH < 2**7 and 71*WIDTH+28*30 < 99*WIDTH
    assert 99*108_000 < SHIFT
    assert [p for p in [2]+odd_primes(63) if 62 % (p-1) == 0] == [2, 3]
    assert [k for k in range(1, 13) if 62 % totient(k) == 0] == [1, 2, 3, 4, 6]
    for r, expected in ((1, (8, 201, 516, 2_007_835_830, 328_458_240, 9)),
                        (2, (10, 333, 2355, 4_412_330_782_860, 329_313_600, 11))):
        result = ceiling(r)
        assert result == expected
        print("Extension cap", r, "support size, last bound, supports, M, degree, extra", result)
    assert 2**30 <= 4*DEGREE < 2**31
    elliptic_limits()
    print("Finite-field trace comparisons", trace_checks())
    print("Specialization congruence comparisons", reduction_checks())
