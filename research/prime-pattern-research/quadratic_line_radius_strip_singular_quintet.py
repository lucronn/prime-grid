"""Finite bounds and five-moment controls for the two-width schedule."""

from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, isqrt

from cf_sieve import prime_quotients
from quadratic_line_radius_strip_singular_twist import signed
from quadratic_line_radius_strip_singular_witness import (
    EXPONENT, difference, forward, jacobi, prime, ring_trace,
)
from quadratic_line_radius_strip_ternary_line import SQUARE, log_interval


SMALL, LARGE = 1_950_000, 2_097_000
Y, HEIGHT, LEVEL, ORDINARY = 2**17, 221_267_000, 27_585_000, 110_630_000
L, U, A = 332_192_809, 332_192_837, 69_863_448
EPS, GRID = F(1, 2**120), 10**16
LOG2, LOG2_HI = log_interval(3)
ORDER = 2**21-1
ODD = (1, 3, 5, 7, 9)


def geometry():
    log3, log3_hi = log_interval(2)
    power = EXPONENT+13
    assert power*log3-LOG2_HI > L*LOG2_HI
    assert L*LOG2 > 99_999_999*(3*LOG2_HI+log_interval(9)[1])
    assert 110_730_945*LOG2_HI < A*log3 < A*log3_hi < 110_730_946*LOG2
    assert 3*A*log3_hi < U*LOG2
    count, _ = prime_quotients(17)
    bits = sum(i*(count[2**i]-count[2**(i-1)]) for i in range(3, 18))
    step = 48+110_730_946+bits
    print("Wheel primes, wheel and step bit caps, count floor exponent",
          count[Y]-2, bits, step, L-step-1)
    assert HEIGHT <= L-step-1 and U-110_730_945 < 222_000_000
    assert 2*LEVEL+(U+1)//2+500 < HEIGHT and step+2*LEVEL < L
    assert U*LOG2_HI < 2**28 and 1+ORDINARY < 2**27
    assert 2*ORDINARY+8*27+120 < HEIGHT
    for n in (SMALL, LARGE):
        top = F((2*n-1)**2, 3**13)+1
        assert top < 3**(3*A-power) and 8*n > 3**13
        assert 2*n < Y**2 and n < ORDER
        J = n*(n-1)//2+3**13//8
        assert J < 2**41
        widths = (21*(J+1)*(2+J.bit_length())+1)//2
        print("n, A/X cap, J, bytes/mask, summed product widths",
              n, float(top), J, (21*(J+1)+7)//8, widths)


def cover():
    residues = (1, 5, 8, 35, 11, 28, 268, 15, 6, 1, 2)
    pending = range(1, 2*LARGE, 2)
    for b, a in zip((3, 5, 7, 9, 13, 19, 21, 23, 27, 29, 35), residues):
        q = (1+3*b*b)//4
        assert prime(q) and pow(3*a, (q-1)//2, q) == q-1
        H = pow(3, (EXPONENT-1)//2, q)
        cubes = {i**3 % q for i in range(q)}
        labels = [(a-3*(H*i)**2) % q for i in range(q)]
        assert 0 not in labels
        bad = [label in cubes for label in labels]
        assert bad == [pow(label, (q-1)//3, q) == 1 for label in labels]
        pending = [v for v in pending if bad[v % q]]
        print("Witness, residue, remaining", q, a, len(pending))
    assert not pending
    for b in (29, 35):
        q = (1+3*b*b)//4
        jacobi(b, q)
        tested = primes = 0
        for a in (2, 3, 4):
            D = 3**a
            for n in range(1+4*D, D**3, 8*D):
                if pow(n, (q-1)//3, q) in (0, 1):
                    continue
                K = (n-1)//(4*D)
                trace = forward(a, K, n, q)
                assert trace == difference(n, q) == ring_trace(n, b, q)
                c, r = divmod(K+D//2, D)
                gap = (r-D//2)**2-c
                clear = c == 0 or gap < 0 or isqrt(gap)**2 != gap
                assert (trace == n-1 and clear) == prime(n)
                tested += 1
                primes += prime(n)
        print("New witness, noncube checks, primes", q, tested, primes)


def schedule():
    error = 1/(2*(17*LOG2)**2)
    low = F("1.781")*17*(1-error)/U
    high = F("1.782")*17*(1+error)/U
    assert low > F(1, 2**24) and high*U*LOG2_HI < 22
    missing = 1+F(1, Y)
    rho = F(U**2, L*LEVEL)*missing**2
    tail = 48*(F(1, Y**2)+F(1, 210*Y))
    false = 44*(1+EPS)*tail/((HEIGHT-120)*LOG2)+F(1, 2**60)+EPS
    debits = {}
    for n in (SMALL, LARGE):
        zero = F(0)
        for j in range(3, 6):
            joint = factorial(j)*(high*U/ORDINARY*missing**(j*(j-1)))**j+EPS
            zero += F(comb(n, j-1), j)*joint
        debits[n] = n*false+zero+F(1, 2**128)
        print("n, pair factor, false, zero, debit", n, float(rho),
              float(n*false), float(zero), float(debits[n]))

    for small, large in ((12, 0), (0, 12), (5, 6), (6, 6)):
        v = F(0)
        for n in [LARGE]*large+[SMALL]*small:
            assert 0 <= v < F(1, 2)
            s = v/(1-v)
            a, b = (5+s)/9, (2+s)/18
            assert 2*a-2*b == (8+s)/9 <= 1
            assert 3*a-6*b == 1 and 6*a-30*b == -s
            assert all(0 <= j*a-j*(j-1)*b <= 1 for j in range(1, 6))
            gain = min(a*n*(1-EPS)*x-b*n*(n-1)*(rho*x*x+EPS) for x in (low, high))
            v = F(int((v+(1-v)*gain-debits[n])*GRID), GRID)
        print("First and second row counts, net floor", small, large, int(v*10**12)/10**12)
        assert (v > F(1, 2)) == (small == large)
    for n in (SMALL, LARGE):
        old = min(n*(1-EPS)*x-comb(n, 2)*(rho*x*x+EPS) for x in (low, high))
        print("n, old three-mark gain", n, float(old))
        assert old < 0


def price():
    visits = 6*SMALL+10*LARGE
    b, f = U-110_730_945-2, U-3
    print("Visits, random bytes, bit caps", visits, 12*222_000_128//8, b, f)
    for ratio in (1, F(3, 2), 2):
        forward_ticks = 2*b+A-1+ratio*(A-1)
        replay_ticks = min(A+b+1+ratio*(A+b-2), 2*f)
        proof = (forward_ticks+replay_ticks)*SQUARE
        budget = 290*86400-proof-F(visits, 1000)
        print("Product rate, proof days, all seconds, per word, per plane",
              float(ratio), float(proof/86400), int(budget), int(budget/16), int(budget/336))


def multiply(left, right):
    total = 0
    while right:
        if right & 1:
            total ^= left
        left <<= 1
        if left > ORDER:
            left ^= (1 << 21) | 5
        right >>= 1
    return total


def power(base, exponent):
    result = 1
    while exponent:
        if exponent & 1:
            result = multiply(result, base)
        exponent >>= 1
        base = multiply(base, base)
    return result


def tag(v):
    return power(2, ((signed(v)-1)//4) % ORDER)


def moments(values):
    answers = [0]*5
    for x in values:
        for j, exponent in enumerate(ODD):
            answers[j] ^= power(x, exponent)
    return answers


def solve(matrix):
    for col in range(len(matrix)):
        pivot = next((i for i in range(col, len(matrix)) if matrix[i][col]), None)
        if pivot is None:
            return None
        matrix[pivot], matrix[col] = matrix[col], matrix[pivot]
        inverse = power(matrix[col][col], ORDER-1)
        matrix[col] = [multiply(x, inverse) for x in matrix[col]]
        for i, row in enumerate(matrix):
            if i != col and row[col]:
                matrix[i] = [x ^ multiply(row[col], y) for x, y in zip(row, matrix[col])]
    return [row[-1] for row in matrix]


def recover(words, domain):
    powers = dict(zip(ODD, words))
    for j in range(2, 11, 2):
        powers[j] = multiply(powers[j//2], powers[j//2])
    for k in range(5, 0, -1):
        coeff = solve([[powers[i+j+1] for j in range(k+1)] for i in range(k)])
        if coeff is None:
            continue
        roots = []
        for tag_value in domain:
            value = 1
            for c in reversed(coeff):
                value = multiply(value, tag_value) ^ c
            if not value:
                roots.append(tag_value)
        return roots if len(roots) == k and moments(roots) == words else None
    return [] if not any(words) else None


def controls():
    assert ORDER == 7**2*127*337 and all(prime(p) for p in (7, 127, 337))
    assert power(2, ORDER) == 1 and all(power(2, ORDER//p) != 1 for p in (7, 127, 337))
    domain = [tag(v) for v in range(1, 16, 2)]
    count = 0
    for j in range(6):
        for marked in combinations(domain, j):
            assert recover(moments(marked), domain) == list(marked)
            count += 1
    for n in (SMALL, LARGE):
        edges = [tag(v) for v in (1, 3, 5, 2*n-3, 2*n-1)]
        assert recover(moments(edges), edges) == edges
    omitted = {power(2, j) for j in range(LARGE//2, ORDER-LARGE//2)}
    space = list(range(1, 16))
    scale = 0
    while omitted.intersection(space):
        space = [multiply(x, 2) for x in space]
        scale += 1
        assert scale <= 15*len(omitted)
    for indices in ([1, 2, 3], [1, 2, 4, 7], [1, 2, 4, 8, 15]):
        marked = [space[i-1] for i in indices]
        assert not moments(marked)[0] and recover(moments(marked), space) == marked
    assert moments(space[:5]) == moments(space[5:]) and moments(space[:5])[0]
    assert recover(moments(space[5:]), space) == space[:5]
    print("Subsets, omitted words, scale, colliding moments",
          count, len(omitted), scale, moments(space[:5]))


def rows(heights):
    step = 2304*35
    start = next(a for a in range(1792, step, 2304) if a % 35 == 1)
    centers = labels = marks = nonzero = decoded = 0
    for h in heights:
        B = 3**h
        for n in (4, 6):
            low = B*(2*n-1)**2+13
            end = min(low+4*step, B*(2*n+1)**2)
            domain = [tag(v) for v in range(1, 2*n, 2)]
            for center in range(low+(start-low) % step, end, step):
                answers = [0]*5
                marked = []
                for i, x in enumerate(domain):
                    N = center-B*(2*i+1)**2
                    assert N % 24 == 13 and N % 5 and N % 7
                    if sum(N % d == 0 for d in range(1, isqrt(N)+1)) % 2:
                        marked.append(x)
                    for y in range(1, isqrt(N//4)+1, 2):
                        rem = N-4*y*y
                        if isqrt(rem)**2 == rem:
                            for j, u in enumerate(ODD):
                                answers[j] ^= power(x, u)
                assert moments(marked) == answers
                if len(marked) <= 5:
                    assert recover(answers, domain) == marked
                    decoded += 1
                centers += 1
                labels += n
                marks += len(marked)
                nonzero += answers[0] != 0
    print("Heights, centers, labels, marks, nonzero, decoded",
          heights, centers, labels, marks, nonzero, decoded)


if __name__ == "__main__":
    geometry()
    schedule()
    price()
    controls()
    cover()
    rows((7, 9))
    rows((11, 13))
