"""Short-ray contraction and exact collisions of finite projection moments."""

from cmath import exp
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, pi, sin
from time import process_time

from probe import HI, LO
from quadratic_single_bounds import B, M, N
from quadratic_theta_block import theta
from structure import primes_through


DEGREE = 12
PROJECTIONS = (-1/16, -7/128, -1/64, 0, 3/128, 1/16)
WEIGHTS = (3/32, 4/32, 5/32, 6/32, 7/32, 7/32)


def geometric(turns, length):
    """Mean of exp(2πij·turns), 1 ≤ j ≤ length, with exact zero branch."""
    if turns == 0:
        return 1
    return exp(1j*pi*(length+1)*turns)*sin(length*pi*turns)/(length*sin(pi*turns))


def phase_moments(turns, length):
    moments = [exp(2j*pi*turns)]*(DEGREE+1)
    size = 1
    while size < length:
        phase = exp(2j*pi*(size*turns % 1))
        updated = []
        for r, first in enumerate(moments):
            second = sum(comb(r, a)*moments[a] for a in range(r+1))
            updated.append((first+phase*second)/2**(r+1))
        moments = updated
        size *= 2
    assert size == length
    return moments


def ray_checks():
    costs = [0.0]*3
    largest = [0.0]*2
    start = process_time()
    assert sum(WEIGHTS) == 1 and max(map(abs, PROJECTIONS)) <= 1/16
    samples = tuple(zip(WEIGHTS, PROJECTIONS))
    moments = [sum(weight*(-2j*pi*u)**r for weight, u in samples)/factorial(r)
               for r in range(DEGREE+1)]
    setup = process_time()-start
    remainder = exp(pi/8).real*(pi/8)**(DEGREE+1)/factorial(DEGREE+1)
    queries = 0
    for power, turns in product(range(17), (0, 2**-46, 1/4, 37/173)):
        length = 2**power
        start = process_time()
        direct = sum(weight*sum(exp(2j*pi*j*(turns-u/length)) for j in range(1, length+1))
                     for weight, u in samples)/length
        costs[0] += process_time()-start
        start = process_time()
        exact = sum(weight*geometric(turns-u/length, length) for weight, u in samples)
        costs[1] += process_time()-start
        start = process_time()
        estimate = sum(x*y for x, y in zip(moments, phase_moments(turns, length)))
        costs[2] += process_time()-start
        for i, observed in enumerate((exact, estimate)):
            largest[i] = max(largest[i], abs(observed-direct))
        queries += 1
    assert largest[0] < 1e-10 and largest[1] < remainder+1e-10
    print("Queries, moment setup, direct, geometric, doubling CPU", queries, setup, *costs)
    print("Analytic remainder, geometric and moment discrepancies", remainder, *largest)


def witness():
    """Depth-first binomial shifts, taking the smallest allowed shift first."""
    visits = 0

    def extend(coefficients, shifts):
        nonlocal visits
        visits += 1
        assert visits <= 8192
        if len(shifts) == DEGREE+1:
            return coefficients, shifts
        for shift in range(1, 1025-len(coefficients)):
            candidate = coefficients+[0]*shift
            for i, value in enumerate(coefficients, shift):
                candidate[i] -= value
                if abs(candidate[i]) > 1:
                    break
            else:
                found = extend(candidate, shifts+[shift])
                if found:
                    return found
        return None

    coefficients, shifts = extend([1], [])
    assert coefficients[0] == 1 and len(coefficients) <= 1024
    assert all(c in (-1, 0, 1) for c in coefficients)
    signed = [(i, c) for i, c in enumerate(coefficients) if c]
    for r in range(DEGREE+1):
        assert sum(c*i**r for i, c in signed) == 0
    assert sum(c*i**(DEGREE+1) for i, c in signed) != 0
    points = [((1+3*i, -5+2*i, 13-i, 7*i), c) for i, c in signed]
    checks = 0
    for a in range(DEGREE+1):
        for b in range(DEGREE+1-a):
            for d in range(DEGREE+1-a-b):
                for e in range(DEGREE+1-a-b-d):
                    assert sum(c*x**a*y**b*z**d*w**e for (x, y, z, w), c in points) == 0
                    checks += 1
    assert checks == comb(DEGREE+4, 4)
    print("Shifts, degree, visits, points per side, monomials",
          shifts, len(coefficients)-1, visits, len(signed)//2, checks)


def progression_bounds():
    T = N//2-M//2
    det_upper = M//2-1+2*(24_250_000+25)
    distance = T-100_025-Q(det_upper, 4)-12*4096-1_400_000-10
    assert distance > 167_000
    assert 10*sum(range(1, DEGREE+2))+DEGREE+1 < 1024
    mass = 2046*(4*HI+Q(6*N, 25*B))
    assert mass < 8200 and 2*2046 < 4096
    # The next elementary symmetric sum is at most (e*8200/36000)^36000.
    assert (Q(272, 100)*8200/36000)**3 < Q(1, 4)
    assert B+Q(6*N, 25) < 2**27
    assert 38*36_000+16-1_400_000 < -31_900
    print("Displacement margin in bits, density sum upper", float(distance), float(mass))


def forced_factors():
    # Exclude divisors of the resultant, both endpoint norms and a nonzero
    # discriminant. Each quartic coefficient is below 2^10 X^2.
    assert factorial(7).bit_length()+7*(2*N+12) < 15*N
    assert B+Q(25*N, 25)+380 < 2**28
    # The total logarithmic contribution of all excluded primes to a^4+1.
    small = 64*HI+3
    large = 2**28*32*HI/(2**32-1)
    assert small+large < 50
    assert HI+4*50+4*321*HI*Q(2**28, 2**80) < 4*(80*LO-1)
    assert 200 > 6*20
    step_bits = 190*4*321
    available = 1_399_800-step_bits-1
    # For i <= 35999 bound binomial(2^27, i) * 2048^i by its last majorant.
    assert 3*2**38 < 35_999*2**25
    rounding = 16+25*35_999
    assert available-16_401 > rounding+10
    print("Forced step bit cap, progression length bits, rounding bits",
          step_bits, available, rounding)

    primes = [p for p in primes_through(257) if p % 8 == 1]
    roots = lifts = repeated = 0
    for p in primes:
        simple = [a for a in range(p) if ((a+2)**4+1) % p == 0]
        double = [a for a in range(p) if ((a+2)**2+1) % p == 0]
        assert len(simple) == 4 and len(double) == 2
        roots += len(simple)
        for a in simple:
            assert sum(((a+p*i+2)**4+1) % (p*p) == 0 for i in range(p)) == 1
            lifts += p
        for a in double:
            assert all(((a+p*i+2)**2+1)**2 % (p*p) == 0 for i in range(p))
            repeated += p
    assert len(theta(17)) == 1
    for p, q in combinations(primes, 2):
        assert len(theta(p*q)) == 2
    print("Split primes, simple roots, lifts, repeated controls, parity pairs",
          len(primes), roots, lifts, repeated, comb(len(primes), 2))


if __name__ == "__main__":
    ray_checks()
    witness()
    progression_bounds()
    forced_factors()
