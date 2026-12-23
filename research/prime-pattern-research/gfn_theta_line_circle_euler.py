"""Low binary digits of ordinary circle counts from sparse unary quotients."""

from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial, isqrt, prod


def order(x):
    if not x:
        return float("inf")
    if isinstance(x, F):
        return order(x.numerator)-order(x.denominator)
    return (x & -x).bit_length()-1


def interpolate(h):
    nodes = [(F(5**j)+F(1, 5**j))/2 for j in range(1, 2*h, 2)]
    return [prod(((1-y)/(x-y) for y in nodes if y != x), start=F(1)) for x in nodes]


def eval_pair(d, weights):
    return sum(w*(F(d**j)+F(1, d**j))/2 for j, w in zip(range(1, 2*len(weights), 2), weights))


def pair_checks():
    # At u=1 the Taylor error reaches its first omitted valuation through h=5.
    # Take d=4+sqrt(17) in the 2-adic integers using a finite square-root lift.
    root = 1
    for b in range(3, 40):
        if (root*root-17) % (1 << (b+1)):
            root += 1 << (b-1)
    assert (root*root-17) % (1 << 40) == 0
    partial = 0
    for j in range(5):
        partial += (-4)**j*comb(2*j, j)
        h = j+1
        assert order(root*partial-1) == 2*h+h.bit_count()
        assert order(prod(h*h-k*k for k in range(h))) == 2*h-h.bit_count()-1
    for h in range(1, 10):
        weights = interpolate(h)
        bits = 4*h-1
        assert sum(weights) == 1
        for j, w in enumerate(weights):
            denominator = 2*(h-1)+order(factorial(h-1-j)*factorial(h+j))
            assert order(w) == -denominator
        assert all(eval_pair(5**z, weights) == 1 for z in range(h))
        assert order(eval_pair(5**h, weights)-1) == bits
        assert all(order(eval_pair(d, weights)-(2-d % 4)) >= bits for d in range(1, 66, 2))
        print("Degrees, bits, max denominator", h, bits, max(-order(c) for c in weights))
    # Check every positive odd representative up to the precision of h=5.
    # The high denominator guard is applied before the reduction.
    h = 5
    weights = interpolate(h)
    denominator = 2**(1+max(-order(w) for w in weights))
    modulus = denominator << (4*h-1)
    multipliers = [residue(w*denominator/2, modulus) for w in weights]
    for d in range(1, 1 << (4*h-1), 2):
        inv = pow(d, -1, modulus)
        forward, backward = d, inv
        total = 0
        for scale in multipliers:
            total += scale*(forward+backward)
            forward = forward*d*d % modulus
            backward = backward*inv*inv % modulus
        assert (total-denominator*(2-d % 4)) % modulus == 0
    print("All odd representatives at 19 bits", 2**18)


def residue(x, modulus):
    return x.numerator*pow(x.denominator, -1, modulus) % modulus


# Sparse polynomials in E2, E4 and E6. Indices encode powers, not q-exponents.
ONE = (0, 0, 0)
E2 = {(1, 0, 0): F(1)}
DELTA = {(0, 3, 0): F(1, 1728), (0, 0, 2): -F(1, 1728)}
B_EVEN = [
    F(1, 6), -F(1, 30), F(1, 42), -F(1, 30), F(5, 66), -F(691, 2730),
    F(7, 6), -F(3617, 510), F(43867, 798), -F(174611, 330),
    F(854513, 138), -F(236364091, 2730),
]
DIFFERENTIALS = [
    {(2, 0, 0): F(1, 12), (0, 1, 0): -F(1, 12)},
    {(1, 1, 0): F(1, 3), (0, 0, 1): -F(1, 3)},
    {(1, 0, 1): F(1, 2), (0, 2, 0): -F(1, 2)},
]


def add_scaled(result, poly, factor, shift=ONE):
    for powers, value in poly.items():
        key = tuple(x+y for x, y in zip(powers, shift))
        result[key] += factor*value


def derivative(poly):
    result = defaultdict(F)
    for powers, value in poly.items():
        for i, exponent in enumerate(powers):
            if exponent:
                tail = list(powers)
                tail[i] -= 1
                add_scaled(result, DIFFERENTIALS[i], value*exponent, tail)
    return {k: v for k, v in result.items() if v}


def coordinates(poly, columns):
    keys = sorted(set(poly).union(*columns))
    rows = [[col.get(k, F(0)) for col in [*columns, poly]] for k in keys]
    assert len(keys) == len(columns)
    for j in range(len(columns)):
        pivot = next(i for i in range(j, len(rows)) if rows[i][j])
        rows[j], rows[pivot] = rows[pivot], rows[j]
        rows[j] = [x/rows[j][j] for x in rows[j]]
        for i in range(len(rows)):
            if i != j and rows[i][j]:
                rows[i] = [x-rows[i][j]*y for x, y in zip(rows[i], rows[j])]
    return [row[-1] for row in rows]


def classical(j):
    """Eisenstein and cusp basis at weight 2j through weight 24."""
    scale = -4*j/B_EVEN[j-1]
    if j == 1:
        return [(E2, scale)]
    b = j % 2
    a = (j-3*b)//2
    base = defaultdict(F, {(0, a, b): F(1)})
    result = [(base, scale)]
    if a < 3:
        return result
    cusp = defaultdict(F)
    add_scaled(cusp, DELTA, 1, (0, a-3, b))
    result.append((cusp, F(1)))
    first = scale-(240*a-504*b)
    add_scaled(base, cusp, first)
    if j == 12:
        cusp2 = defaultdict(F)
        for key, value in DELTA.items():
            add_scaled(cusp2, DELTA, value, key)
        result.append((cusp2, F(1)))
        second = scale*(1+2**23)-6*2160-15*240**2-first*(720-24)
        add_scaled(base, cusp2, second)
    return result


def ramanujan(power):
    ratio = {ONE: F(1)}
    columns, labels, scales = [], [], []
    rows = []
    for j in range(1, 13):
        next_ratio = defaultdict(F)
        add_scaled(next_ratio, derivative(ratio), 24)
        add_scaled(next_ratio, ratio, power, (1, 0, 0))
        ratio = dict(next_ratio)
        columns = [derivative(col) for col in columns]
        for kind, (basis, scale) in enumerate(classical(j)):
            columns.append(basis)
            labels.append((j, kind))
            scales.append(scale)
        expansion = coordinates(ratio, columns)
        rows.append({key: v*w for key, v, w in zip(labels, expansion, scales)})
    return rows


def numerator(rows, weights, primary=1):
    """Match divisor sums, canceling cusp terms from high weight down."""
    h = len(weights)
    left = defaultdict(F, {(j, 0): w/2 for j, w in enumerate(weights, 1)})
    guard = max(-order(w/2) for w in weights)
    polys = {p: [F(0)]*(h+1) for p in rows}
    for j in range(h, 0, -1):
        row = rows[primary][j-1]
        top = [key for key in row if key[0] == j]
        powers = (primary,) if len(top) == 1 else (1, 3)
        cols = [{k: rows[p][j-1][k] for k in top} for p in powers]
        scales = coordinates({k: left[k] for k in top}, cols)
        for power, c in zip(powers, scales):
            for key, a in rows[power][j-1].items():
                left[key] -= c*a
                if key[0] < j:
                    guard = max(guard, -order(c*a))
            coeffs = polys[power]
            for k in range(1, j+1):
                coeffs[k] += c*comb(j, k)*24**k*power**(j-k)
    assert not any(left.values())
    return guard, {p: poly for p, poly in polys.items() if any(poly)}


def evaluate(poly, arg):
    value = 0
    for c in reversed(poly):
        value = value*arg+c
    return value


def index(power, j):
    return j*(3*j-1)//2 if power == 1 else j*(j+1)//2


def precision(power, coeffs):
    # Consecutive values capture the fixed divisor of an integer-valued polynomial.
    return -min(order(evaluate(coeffs, index(power, j))) for j in range(2*len(coeffs)-1))


def formulas():
    rows = {p: ramanujan(p) for p in (1, 3)}
    for j in (6, 8, 9, 10, 11, 12):
        a, b = (rows[p][j-1] for p in (1, 3))
        k = int(j == 12)
        determinant = a[j, k]*b[j, k+1]-a[j, k+1]*b[j, k]
        assert determinant
        print("Half weight, determinant order", j, order(determinant))
    for power in (1, 3):
        for h in range(1, 12 if power == 1 else 6):
            bits = 4*h-1
            guard, polys = numerator(rows, interpolate(h), power)
            extra = {p: precision(p, c) for p, c in polys.items()}
            print("Power, degree, bits, extra, shift", power, h, bits, extra, bits+guard)
            yield h, bits, extra, guard, polys
        for w in ([F(9, 8), -F(1, 8)], [F(13, 8), -F(5, 8)]):
            guard, polys = numerator(rows, w, power)
            print("Short control", power, str(w[0]), guard, list(map(str, polys[power])))


def sparse(power, limit):
    terms = {}
    for j in range(-isqrt(limit)-1 if power == 1 else 0, isqrt(2*limit)+2):
        m = index(power, j)
        if m <= limit:
            terms[m] = (-1 if j % 2 else 1)*(1 if power == 1 else 2*j+1)
    return terms


def divide(top, base, limit, modulus=None):
    terms = sorted((k, v) for k, v in base.items() if k)
    quotient = [0]*(limit+1)
    for n in range(limit+1):
        value = top.get(n, 0)
        for j, v in terms:
            if j > n:
                break
            value -= v*quotient[n-j]
        quotient[n] = value if modulus is None else value % modulus
    return quotient


def coefficient_checks():
    # Check every rational row against independently generated Fourier terms.
    limit = 40
    delta = [0, 1]+[0]*(limit-1)
    for m in range(1, limit):
        for _ in range(24):
            for i in range(limit, m, -1):
                delta[i] -= delta[i-m]
    values = {}
    for j in range(1, 13):
        values[j, 0] = [0]+[sum(d**(2*j-1) for d in range(1, n+1) if n % d == 0)
                           for n in range(1, limit+1)]
        if j < 6 or j == 7:
            continue
        if j == 6:
            values[j, 1] = delta
        else:
            # The chosen cusp has a monomial in E4 and E6 as its second factor.
            v = delta
            for a in [2]*((j-6-3*(j % 2))//2)+[3]*(j % 2):
                multiplier = -4*a/B_EVEN[a-1]
                v = [v[i]+int(multiplier)*sum(v[i-k]*values[a, 0][k] for k in range(1, i+1))
                     for i in range(limit+1)]
            values[j, 1] = v
        if j == 12:
            values[j, 2] = [sum(delta[k]*delta[i-k] for k in range(i+1)) for i in range(limit+1)]
    checked = 0
    for p in (1, 3):
        base = sparse(p, limit)
        for j, row in enumerate(ramanujan(p), 1):
            series = divide({m: a*(24*m+p)**j for m, a in base.items()}, base, limit)
            for n in range(1, limit+1):
                assert series[n] == sum(c*n**(j-key[0])*values[key][n] for key, c in row.items())
                checked += 1
    print("Independent differential coefficients", checked)


def short_checks():
    limit = 257+31*768
    circles = [0]*(limit+1)
    for x in range(1, isqrt(limit)+1, 2):
        for y in range(2, isqrt(limit-x*x)+1, 2):
            circles[x*x+y*y] += 1
    divisor = [0]*(limit+1)
    for d in range(1, limit+1, 2):
        for n in range(d, limit+1, 2*d):
            divisor[n] += 2-d % 4
    targets = range(5, limit+1, 12)
    assert all(divisor[n] == 2*circles[n] for n in targets)
    for c in (1, 5):
        base = {}
        top = {}
        for j in range(-isqrt(limit), isqrt(limit)+1):
            m = 6*j*j-c*j
            if m <= limit:
                base[m] = 1 if j % 2 == 0 else -1
                top[m] = -j*base[m]
        jacobi = divide(top, base, limit)
        assert all(jacobi[n] == circles[n] for n in targets)
        if c == 1:
            print("Exact signed derivative coefficients per orientation", len(targets))
    assert divisor[25] == 3 and circles[25] == 1
    for p in (1, 3):
        base = sparse(p, limit)
        # At p=3 the numerator is -T_m/3 after doubling.
        top = {m: -a*index(p, m) for m, a in base.items()}
        lifted = divide(top, base, limit, 256)
        short = {m: -a*(m*(7+3*m)//2 if p == 1 else m*(9+m)//2)
                 for m, a in base.items()}
        five = divide(short, base, limit, 64)
        assert all(five[n] == (10*p*circles[n]) % 64 for n in targets if n % 256 == 1)
        board = list(range(257, limit+1, 768))
        assert len(board) == 32 and all(n in targets for n in board)
        read = [five[n]//2*pow(5*p, -1, 32) % 32 for n in board]
        bitmap = sum((v % 2) << i for i, v in enumerate(read))
        moment = sum(i*v for i, v in enumerate(read)) % 32
        assert moment == sum(i*jacobi[n] for i, n in enumerate(board)) % 32
        masks = 0
        for width in (16, 8, 4, 2, 1):
            for start in range(0, len(board), width):
                bits = (bitmap >> start) % (1 << width)
                parity = sum(circles[n] for n in board[start:start+width]) % 2
                assert bits.bit_count() % 2 == parity
                masks += 1
        print("Power, masks, odd positions, moment", p, masks, bitmap.bit_count(), moment)
        eligible = [n for n in targets if n % 1024 == 1]
        assert all(lifted[n] == 2*p*circles[n] % 256 for n in eligible)
        bad = [n for n in targets if n % 128 == 1 and lifted[n] != 2*p*circles[n] % 256]
        assert bad
        print("Power, seven-bit targets, weaker-shift failures", p, len(eligible), len(bad))


if __name__ == "__main__":
    pair_checks()
    list(formulas())
    coefficient_checks()
    short_checks()
