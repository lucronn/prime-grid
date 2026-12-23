"""Affine interval thinning, exact Fourier constants and modular progression sums."""

from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial
from random import Random
from time import process_time

from flint import ctx

from quadratic_log import M, P, SIZE, is_prime, scalar_log
from quadratic_projection import MOD, PREFIX, floor_sum, zeros
from quadratic_queries import RAW as Q, reduced_rows
from structure import primes_through

K = (547*Q+999)//1000
FIRST_BUCKET = K//3
AFFINE = Random(67_108_879)
SLOPE = AFFINE.randrange(1, Q)
OFFSET = AFFINE.randrange(Q)
WEIGHTS = [AFFINE.randrange(MOD) for _ in range(3)]


def arctan_bounds(d):
    terms = [F((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(12)]
    return sum(terms), sum(terms[:-1])


def sine_bounds(x):
    """Bounds for sin(pi*x) on [0,1/2] by alternating Taylor polynomials."""
    assert 0 <= x <= F(1, 2)
    lo, hi = F(3141592653589, 10**12), F(3141592653590, 10**12)
    # Bound each power separately so the interval can straddle the maximum.
    lower = upper = 0
    for j in range(10):
        a = (lo*x)**(2*j+1)/factorial(2*j+1)
        b = (hi*x)**(2*j+1)/factorial(2*j+1)
        if j % 2:
            lower -= b
            if j < 9:
                upper -= a
        else:
            lower += a
            upper += b
    return lower, upper


def fourier():
    assert is_prime(Q) and SIZE < Q
    a, b = arctan_bounds(5)
    c, d = arctan_bounds(239)
    assert F(3141592653589, 10**12) < 16*a-4*d < 16*b-4*c < F(3141592653590, 10**12)
    missed = F(Q-K, Q)
    first, third, others = F(315, 1000), F(96, 1000), F(48, 1000)
    energy = F(50, 1000)
    for j in range(1, 8):
        x = (j*missed) % 1
        lower, upper = sine_bounds(min(x, 1-x))
        dl, du = sine_bounds(F(j, Q))
        if j == 1:
            assert upper/(Q*dl) < first
            assert missed*(1-missed)-2*(lower/(Q*du))**2 < energy
        elif j == 3:
            assert upper/(Q*dl) < third
        elif j == 7:
            assert 1/(Q*dl) < others
        else:
            assert upper/(Q*dl) < others
    for shape in ((1, 2, -3), (1, 3, -4)):
        assert sum((y-3*x) % Q == 0 or (y+3*x) % Q == 0
                   for x in shape for y in shape) == 1
    residual = 2*third*others + 4*others**2
    error = third*energy + (first-2*third/3)*residual
    assert missed**3 + error < missed**2/2
    print("Fourier error, available gap", float(error), float(missed**2/2-missed**3))
    checks = 0
    for q in primes_through(97)[2:]:
        m = 453*q//1000
        for t in range(2, q):
            pairs = sum(((1-t)*u+t*v) % q < m for u in range(m) for v in range(m))
            assert pairs <= (m*m+1)//2
            if t in (q-1, 2, (q+1)//2):
                assert pairs == (m*m+1)//2
            checks += 1
    print("Small-field triple shapes checked", checks)


def prior():
    alpha = F(K, Q)
    pair = 1-(1-alpha)**2
    triple = 1-(1-alpha)**2/2
    a, b = pair-triple/3, pair/2-triple/3
    lengths = [FIRST_BUCKET]
    tail = K-FIRST_BUCKET
    while tail > 1:
        lengths.append(tail//2)
        tail -= lengths[-1]
    lengths.append(1)
    same = F(sum(v*(v-1) for v in lengths), Q*(Q-1))
    assert sum(lengths) == K and len(lengths)-1 == 26 and FIRST_BUCKET <= K//2
    assert max(FIRST_BUCKET, K-FIRST_BUCKET) <= 2**25
    for h in range(1, 7):
        chance = [0, alpha, pair, triple, triple, triple, triple][h]
        if h >= 4:
            chance -= comb(h, 2)*same/6
        assert a*h-b*h*(h-1) <= chance
    assert b > 0 and a-6*b < 0
    collision = F(K*((K-1)//P), Q*(Q-1))
    print("Retained, pair in same bucket, pair residue collision", K, float(same), float(collision))
    for rate in (F(3, 2), F(11, 5)):
        success = (a*rate-F(11, 10)*(b+collision/2)*rate**2)*(1-F(1, P))
        assert success-F(1, 2**100) > F(1, 2)
        print("Mean, modeled lower bound", float(rate), float(success))
    print("Seconds per hash position", 26_935_000/(K-1))


def antidifference():
    """R(z-q)-R(z) = w(z) with w quadratic, all calculations modulo p^2."""
    result = [0]*4
    for j, c in enumerate(WEIGHTS):
        for degree, factor in enumerate(PREFIX[j]):
            for k in range(degree+1):
                result[k] -= c*factor*comb(degree, k)*pow(Q, j-k, MOD)
    return [v % MOD for v in result]


R = antidifference()


def weight(z):
    a, b, c = WEIGHTS
    return (a+z*(b+c*z)) % MOD


def interval_mass(start, step, n, left, right):
    # Express R(A*j+B-q*y) once, then change only the intercept of the floor.
    if not n:
        return 0
    a = SLOPE*step % Q
    b = (SLOPE*start+OFFSET) % Q
    poly = {}
    for i in range(4):
        for j in range(4-i):
            coefficient = sum(R[t]*comb(t, i)*comb(t-i, j)*b**(t-i-j) for t in range(i+j, 4))
            poly[i, j] = coefficient*a**i*(-Q)**j % MOD
    lo = floor_sum(n, a, b+Q-left, Q, poly)
    hi = floor_sum(n, a, b+Q-right, Q, poly)
    return (lo-hi) % MOD


def guarded(start, step, n, left, right, forbidden):
    total = interval_mass(start, step, n, left, right)
    for residue in forbidden:
        j = (residue-start)*pow(step, -1, P) % P
        if j < n:
            total -= interval_mass(start+step*j, step*P, (n-1-j)//P+1, left, right)
    return total % MOD


def position(i):
    return (SLOPE*i+OFFSET) % Q


def direct(start, step, n, left, right, forbidden):
    return sum(weight(z) for i in range(start, start+step*n, step)
               if i % P not in forbidden and left <= (z := position(i)) < right) % MOD


def interval_checks():
    forbidden = zeros(P)
    tests = 0
    for step in (1, 2, 31, 37, 1147, Q, Q+1):
        for start in (0, 1768, 3395, Q-7):
            for n in (0, 1, 5, 17, 133):
                left, right = sorted([AFFINE.randrange(Q+1) for _ in range(2)])
                args = (start, step, n, left, right, forbidden)
                assert guarded(*args) == direct(*args)
                tests += 1
    print("Direct affine controls, coefficients", tests, SLOPE, OFFSET, WEIGHTS)
    for d in (1, 31, 37, 1147):
        start = process_time()
        rows = [(r, d, (SIZE-1-r)//d+1) for r in zeros(d)]
        total = sum(guarded(*row, 0, K, forbidden) for row in rows) % MOD
        elapsed = process_time()-start
        parts = sum(guarded(*row, left, right, forbidden) for row in rows
                    for left, right in [(0, FIRST_BUCKET), (FIRST_BUCKET, K)])
        assert parts % MOD == total
        if d == 1147:
            assert total == sum(direct(*row, 0, K, forbidden) for row in rows) % MOD
        print("Divisor, retained mass, CPU", d, total, elapsed)


def search(values):
    left, right = 0, K
    visits = calls = 0
    while right-left > 1:
        width = FIRST_BUCKET if calls == 0 else (right-left)//2
        cut = left+width
        visits += width
        calls += 1
        if sum(v for z, v in values.items() if left <= z < cut) % MOD:
            right = cut
        else:
            left = cut
    assert calls <= 26 and visits <= K-1
    return left, visits, calls


def replay():
    rows = reduced_rows()
    cases = successes = selected = 0
    for _ in range(12):
        a, b = AFFINE.randrange(1, Q), AFFINE.randrange(Q)
        for length in range(1, len(rows)+1):
            for subset in combinations(rows, length):
                values = {}
                for i, shift, defect in subset:
                    if not defect:
                        z = (a*i+b) % Q
                        if z < K:
                            values[z] = weight(z)*scalar_log(shift+1) % MOD
                z, _, _ = search(values)
                cases += 1
                if values:
                    selected += 1
                    successes += z in values
                    if sum(values.values()) % MOD:
                        assert z in values
    assert search({K-1: P}) == (K-1, K-1, 26)
    assert search({0: 1, K-1: -1})[0] == 0
    assert search({0: P, 1: -P})[0] == K-1
    print("Replays, nonempty retained sets, recovered", cases, selected, successes)


if __name__ == "__main__":
    ctx.threads = 1
    fourier()
    prior()
    interval_checks()
    replay()
