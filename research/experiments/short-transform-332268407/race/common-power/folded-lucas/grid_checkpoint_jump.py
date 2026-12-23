"""Test fixed rational jumps on the standard Mersenne and Proth chains."""

from hashlib import sha256
from itertools import product
from statistics import median
from time import process_time

from flint import ctx, fmpz, nmod_mat, nmod_poly

from grid_return_checkpoint import DIGEST, NEW
from grid_return_supply import H, M, make_grid
from grid_return_window import EXPECTED, OUTPUT


def fixed_stride_inputs():
    rows, cols = make_grid()
    old, new = OUTPUT.read_bytes(), NEW.read_bytes()
    assert sha256(old).hexdigest() == EXPECTED and sha256(new).hexdigest() == DIGEST
    row, column = 684, 2949
    pos, bit = row*1024 + column//8, 1 << (column%8)
    assert old[pos] & bit and not new[pos] & bit
    d = rows[row]*cols[column]
    q = 524453
    assert fmpz(q).is_prime() and (d*pow(2, M, q) + 1) % q == 0
    print("Proth row, column, multiplier, divisor", row, column, d, q)
    p = 332192879
    r = 2*p+1
    assert fmpz(p).is_prime() and fmpz(r).is_prime()
    assert pow(2, p, r) == 1 and r % 24 == 23
    root = pow(3, (r+1)//4, r)
    assert root*root % r == 3
    for jump, width, height in ((165480, 59, 34), (110000, 67, 45)):
        # The base-three chain and the standard Lucas-Lehmer trace,
        # each evaluated at a known prime divisor of the full candidate.
        proth = [pow(3, H, q)]
        e = pow(2, jump, q-1)
        for _ in range((M-1)//jump):
            proth.append(pow(proth[-1], e, q))
        trace = [4]
        a, b = 2+root, 2-root
        e = pow(2, jump, r-1)
        for _ in range((p-2)//jump):
            a, b = pow(a, e, r), pow(b, e, r)
            trace.append((a+b) % r)
        for values, modulus, offset in ((proth, q, 0), (trace, r, 2)):
            # Check the first two long jumps by straight iteration.
            value = values[0]
            for expected in values[1:3]:
                for _ in range(jump):
                    value = (value*value - offset) % modulus
                assert value == expected
            assert len(values) == len(set(values))
            print("Divisor, jump, transitions", modulus, jump, len(values)-1)
            exact_fit_bound(values, modulus)
            rectangle(values, modulus, width, height)


def exact_fit_bound(values, q):
    # Construct a reduced fraction of degrees (s-1,s) at the first 2s inputs.
    s = (len(values)-1)//2
    xs = values[:2*s]
    vanishing = nmod_poly([1], q)
    interpolant = nmod_poly([], q)
    for x, y in zip(xs, values[1:]):
        correction = (y-int(interpolant(x))) * pow(int(vanishing(x)), -1, q) % q
        interpolant += vanishing*correction
        vanishing *= nmod_poly([-x, 1], q)
    f, g = vanishing, interpolant
    a, b = nmod_poly([], q), nmod_poly([1], q)
    while g.degree() >= s:
        quotient, remainder = divmod(f, g)
        f, g = g, remainder
        a, b = b, a-quotient*b
    assert (g.degree(), b.degree()) == (s-1, s) and g.gcd(b).degree() == 0
    assert all(int(b(x)) and (int(g(x))-y*int(b(x))) % q == 0 for x, y in zip(xs, values[1:]))
    print("Minimum rational degree for first", 2*s, "steps", s)


def rectangle(values, q, width, height):
    size = width*height
    assert size <= len(values)-1
    matrix = nmod_mat(size, size, q)
    for row, (x, y) in enumerate(zip(values[:size], values[1:])):
        powers = [1]
        for _ in range(1, width):
            powers.append(powers[-1]*x % q)
        scalar = 1
        for j in range(height):
            for i, value in enumerate(powers):
                matrix[row, j*width+i] = scalar*value % q
            scalar = scalar*y % q
    rank = matrix.rank()
    assert rank == size
    outside = len(values)-1-size
    print("Rank, degree-two hit ceiling, minimum degree-two maps",
          rank, outside+width+2*(height-1), -(-rank//(width+2*(height-1))))



def orbit(n, seed, offset, steps):
    values = [seed]
    for _ in range(steps):
        values.append((values[-1]**2 - offset) % n)
    return values


def evaluate(poly, x, n):
    y = 0
    for coefficient in reversed(poly):
        y = (x*y + coefficient) % n
    return y


def fit(n, values, jump, degree):
    # Interpolate P/Q, with Q monic, on 2d+1 successive frames.
    matrix = []
    for i in range(2*degree+1):
        x, target = values[i], values[i+jump]
        powers = [pow(x, j, n) for j in range(degree+1)]
        row = powers + [-target*a % n for a in powers[:-1]]
        matrix.append(row + [target*powers[-1] % n])
    for i in range(len(matrix)):
        j = next(j for j in range(i, len(matrix)) if matrix[j][i])
        matrix[i], matrix[j] = matrix[j], matrix[i]
        inverse = pow(matrix[i][i], -1, n)
        matrix[i] = [t*inverse % n for t in matrix[i]]
        for j, row in enumerate(matrix):
            if j != i and row[i]:
                matrix[j] = [(a-row[i]*b) % n for a, b in zip(row, matrix[i])]
    result = [row[-1] for row in matrix]
    return result[:degree+1], result[degree+1:] + [1]


def success(n, values, jump, P, Q):
    hits = []
    for i, target in enumerate(values[jump:]):
        a, b = evaluate(P, values[i], n), evaluate(Q, values[i], n)
        if b and (a - target*b) % n == 0:
            hits.append(i)
    return hits


def limit(count, degree, r):
    penalty = 2*degree * ((1 << (r+2)) - 2*r - 4)
    return (count + r + penalty) // (r+1)


def check(hits, count, degree):
    assert len(hits) <= min(limit(count, degree, r) for r in range(12))
    selected = set(hits)
    for gap in range(1, 10):
        pairs = sum(i+gap in selected for i in hits)
        assert pairs <= 2*degree * (1 << gap)


def exact_small():
    # Enumerate every fractional linear map up to scaling, including constants.
    for n, seed, offset, steps in ((31, 4, 2, 3), (17, 3, 0, 3)):
        chain = orbit(n, seed, offset, steps)
        assert chain[-1] == (0 if offset else n-1)
        total = 0
        for denominator in [[1, 0], *[[b, 1] for b in range(n)]]:
            for numerator in product(range(n), repeat=2):
                for jump in range(1, steps+1):
                    hits = success(n, chain, jump, numerator, denominator)
                    check(hits, len(chain)-jump, 1)
                total += 1
        print("Prime, fractional linear descriptions", n, total)


def prediction(n, exponent, seed, offset):
    steps = exponent - (2 if offset else 1)
    chain = orbit(n, seed, offset, steps)
    assert chain[-1] == (0 if offset else n-1)
    assert len(set(chain)) == len(chain)
    if not offset:
        assert pow(3, (n-1)//2, n) == n-1
    for jump in (32, 128):
        for degree in (1, 2, 4, 8):
            P, Q = fit(n, chain, jump, degree)
            hits = success(n, chain, jump, P, Q)
            check(hits, len(chain)-jump, degree)
            trained = 2*degree+1
            assert hits == list(range(trained))
            print("Offset, jump, degree, hits beyond training, held out",
                  offset, jump, degree, len(hits)-trained, len(chain)-jump-trained)
    # Charge only evaluation, granting all the precomputed coefficients.
    def predict(x):
        return evaluate(P, x, n)*pow(evaluate(Q, x, n), -1, n) % n

    def direct(x):
        for _ in range(jump):
            x = (x*x - offset) % n
        return x

    start = trained
    for method in (predict, direct):
        times = []
        for _ in range(5):
            tick = process_time()
            answers = [method(x) for x in chain[start:start+32]]
            times.append((process_time()-tick)/32)
        desired = chain[start+jump:start+jump+32]
        correct = sum(a == b for a, b in zip(answers, desired))
        assert correct == (32 if method is direct else 0)
        print(method.__name__, "correct in 32, CPU microseconds per answer", correct, median(times)*1e6)


if __name__ == "__main__":
    ctx.threads = 1
    exact_small()
    prediction(2**521-1, 521, 4, 2)
    d = next(k for k in range(7, 10000, 6) if pow(3, k << 511, (k << 512)+1) == k << 512)
    n = 1 + (d << 512)
    assert fmpz(n).is_prime()
    print("Proth multiplier", d)
    prediction(n, 512, pow(3, d, n), 0)
    for degree in (1, 2, 4, 16, 256, 65536):
        count = 332192807 - 1 - 165480
        bound, r = min((limit(count, degree, r), r) for r in range(30))
        print("Degree, radius, possible hits, fraction", degree, r, bound, bound/count)

    fixed_stride_inputs()
