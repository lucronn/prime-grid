"""Check sparse simultaneous compact returns in the physical quartic panel."""

from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import combinations, product
from json import loads
from math import gcd, prod
from random import Random
from statistics import mean

from flint import fmpq_mat, fmpq_poly

import prime_norm_window_wheel_quarticdevicecost as measured
from prime_norm_window_wheel_quarticrecheck import widths
from prime_norm_window_wheel_quartictriple import END, ROWS, q


Y = fmpq_poly([0, 1])
START = q.START
LOG_SCALE = 65536
LOG_FLOOR = (3**LOG_SCALE).bit_length()-1


def quartic(v, t, u=1):
    return fmpq_poly([1, 0, v*u**2, t*u**3, u**4])


def interpolate(polynomials, residues, denominators):
    """Rational polynomial CRT and its common denominator certificate."""
    modulus = prod(polynomials)
    coefficient = fmpq_poly()
    one = fmpq_poly()
    bound = 1
    for f, g in combinations(polynomials, 2):
        divisor = min(int(f[4]), int(g[4]))**4
        pair, rem = divmod(abs(int(f.resultant(g))), divisor)
        assert rem == 0
        bound *= pair
    if not bound:
        raise ValueError("identical or overlapping polynomials")
    for f, p, d in zip(polynomials, residues, denominators, strict=True):
        other = modulus//f
        common, inverse, _ = other.xgcd(f)
        assert common == 1
        one += other*inverse
        assert bound % int(inverse.denom()) == 0
        coefficient += other*((p*inverse)%f)/d
    assert one == 1
    bound *= prod(denominators)
    assert bound % int(coefficient.denom()) == 0
    return coefficient, bound


def linear_solve(rows, residues, denominators):
    """Equate coefficients in each unscaled monic field using a rational matrix."""
    matrix, rhs = [], []
    for (v, t, u), p, d in zip(rows, residues, denominators, strict=True):
        f = quartic(v, t)
        basis = [fmpq_poly([1])]
        for _ in range(4*len(rows)-1):
            basis.append((basis[-1]*Y % f)/u)
        target = p(Y/u)%f
        for i in range(4):
            matrix.append([power[i] for power in basis])
            rhs.append([target[i]/d])
    solution = fmpq_mat(matrix).solve(fmpq_mat(rhs))
    return fmpq_poly([row[0] for row in solution.tolist()])


def check_interpolation():
    rng = Random(20261220390)
    grid = list(product((1, 5, -7, 11, -17), (-1, 1), (1, 2, 4, 8)))
    shared = repeated = corrupt = checks = 0
    for k in (2, 3, 4, 6, 11):
        for trial in range(12):
            rows = rng.sample(grid, k)
            polynomials = [quartic(*row) for row in rows]
            radix = 2**(7+trial%6)
            numbers = [int(f(radix)) for f in polynomials]
            assert min(numbers) > 1
            shared += any(gcd(a, b) > 1 for a, b in combinations(numbers, 2))
            repeated += len({u for _, _, u in rows}) < k
            integer = rng.choice((3, 6))**(2**(7+trial%3))
            denominators = [rng.randint(1, 19) for _ in rows]
            residues = []
            for (_, _, u), n, d in zip(rows, numbers, denominators, strict=True):
                p = fmpq_poly([0]+[rng.randint(-50, 50)*u**j for j in range(1, 4)])
                p += (integer*d-int(p(radix)))%n
                residues.append(p)
            result, bound = interpolate(polynomials, residues, denominators)
            assert result == linear_solve(rows, residues, denominators)
            modulus = prod(numbers)
            left = (integer-result(radix))*bound
            assert left.denom() == 1 and int(left)%modulus == 0
            if gcd(bound, numbers[0]) == 1:
                damaged = [residues[0]+1, *residues[1:]]
                wrong, _ = interpolate(polynomials, damaged, denominators)
                assert int((integer-wrong(radix))*bound)%modulus != 0
                corrupt += 1
            checks += 1
    assert min(shared, repeated, corrupt) > 0
    try:
        interpolate([quartic(1, 1)]*2, [Y, Y], [1, 1])
    except ValueError:
        pass
    else:
        raise AssertionError("repeated polynomial passed")
    print("interpolants, noncoprime, repeated exponent, rejected corruptions",
          checks, shared, repeated, corrupt)


def tiny_quotients():
    polys = [fmpq_poly(list(c)) for c in product((-1, 0, 1), repeat=4)]
    checks = hits = joint = 0
    for a, v in product((3, 4, 5), (1, -5, 7)):
        x = 2**a
        f = quartic(v, q.high_sign(v, a%2))
        n = int(f(x))
        represented = set()
        for denominator, scale in product(polys, (0, 2)):
            w = denominator*Y**scale
            if gcd(int(w(x)), n) > 1:
                continue
            common, inverse, _ = w.xgcd(f)
            assert common == 1
            inverse_mod = pow(int(w(x)), -1, n)
            for numerator in polys:
                value = int(numerator(x))*inverse_mod % n
                ratio = inverse*numerator % f
                d = int(ratio.denom())
                assert (int(ratio.numer()(x))-d*value)%n == 0
                represented.add(value)
        z3, z6 = 3, 6
        for s in range(1, 32):
            z3, z6 = z3*z3%n, z6*z6%n
            assert (z3, z6) == (pow(3, 2**s, n), pow(6, 2**s, n))
            assert z3*pow(2, 2**s, n)%n == z6
            hits += int(z3 in represented)+int(z6 in represented)
            joint += z3 in represented and z6 in represented
            checks += 2
    print("toy returns, hits, joint", checks, hits, joint)


def block(base, stage, start, width):
    """All log bounds are strict or conservative integers in bits."""
    m = 2**stage
    shift = m//start if base == 6 else 0
    low = (LOG_FLOOR+(base == 6)*LOG_SCALE)*m//LOG_SCALE-shift*start
    high = low+m//LOG_SCALE
    degree = low//start
    k = degree//4+1
    delta = width-1
    den = 424*k+136*(k*(k-1)//2)+16*(k*k//4)*delta
    size = 410+8*shift+(shift+4*k-1)*delta+348*(k-1)+(k-1).bit_length()
    margins = (start-size-den-k-3, low-degree*start-size,
               (degree+1)*start-high-den-2)
    return min(margins), k, degree, shift


def intervals(base, stage, fixed_width=None):
    start = START
    bound = count = 0
    least = END
    parameters = set()
    while start <= END:
        if fixed_width:
            width = min(fixed_width, END-start+1)
        else:
            width, limit = 1, END-start+2
            while width+1 < limit:
                mid = (width+limit)//2
                if block(base, stage, start, mid)[0] > 0:
                    width = mid
                else:
                    limit = mid
        margin, k, degree, shift = block(base, stage, start, width)
        assert margin > 0, (start, width, margin)
        parameters.add((k, degree, shift))
        bound += k-1
        start += width
        count += 1
        least = min(least, margin)
    assert start == END+1
    print("base, stage, fixed, blocks, max hits, min slack bits, parameters",
          base, stage, fixed_width, count, bound, least, sorted(parameters))
    return bound


def physical():
    assert START == 83048202 and END == 84096777 and len(ROWS) == 159
    assert max(abs(v) for v in ROWS) == 239
    # Both tails of f(r A) after scaling to a perturbation of the identity.
    assert 239*2**12+2**6+1 < 2**23
    assert 2**12*239+2**18+1 < 2**23
    assert 17**8 < 2**33
    for base in (3, 6):
        for s in range(26 if base == 3 else 25, 28):
            assert intervals(base, s) == 0
        widths = (20, 20, 18, 11) if base == 3 else (20, 19, 17, 14)
        for stage, bits in enumerate(widths, 28):
            fixed = intervals(base, stage, 2**bits)
            flexible = intervals(base, stage)
            assert flexible <= fixed
            assert fixed <= (1, 4, 40, 5120)[stage-28]


def height_limits(v):
    # The coefficient bounds bracket M(alpha)^64 by lower and sqrt(upper).
    f = quartic(v, 1)
    for _ in range(6):
        even = fmpq_poly([f[0], f[2], f[4]])
        odd = fmpq_poly([f[1], f[3]])
        f = even**2-Y*odd**2
    lower = max(abs(int(f[j]))//c for j, c in enumerate((1, 4, 6, 4, 1)))
    upper = sum(int(a)**2 for a in f.coeffs())
    assert 1 < lower and lower**2 <= upper
    return lower, upper


def ratio_control(v, a, quotient, remainder):
    f = quartic(v, q.high_sign(v, a%2))
    inv = -Y**3-f[3]*Y**2-v*Y
    blocks = [quotient//4+int(i < quotient%4) for i in range(4)]
    polys = [power**j % f for j, power in zip(blocks, (Y, inv, inv, Y), strict=True)]
    capacity = [64-max(abs(int(c)).bit_length() for c in p.coeffs()) for p in polys]
    if min(capacity) < 0:
        return False
    left, right = (0, 3) if remainder >= 0 else (1, 2)
    if capacity[left]+capacity[right] < abs(remainder):
        return False
    shift = min(capacity[left], abs(remainder))
    polys[left] *= 2**shift
    polys[right] *= 2**(abs(remainder)-shift)
    assert all(abs(int(c)) < 2**64 for p in polys for c in p.coeffs())
    p6, w6, p3, w3 = polys
    assert (p6*w3*2**max(0, -remainder)
            - p3*w6*2**max(0, remainder)*Y**quotient)%f == 0
    return True


def joint_rows(pairs):
    panel = widths()
    assert sum(panel.values()) == 109970845
    heights = {v: height_limits(v) for v in panel}
    primes = q.primes_to(2**17)
    totals = Counter()
    surviving = []
    for stage, a in pairs:
        quotient = (2**stage+a//2)//a
        remainder = 2**stage-a*quotient
        assert quotient > 10 and abs(remainder) <= 152
        for v, size in panel.items():
            if a >= START+size:
                continue
            totals["eligible"] += 1
            lower, upper = heights[v]
            if (quotient-10)*(lower.bit_length()-1) > 4*64*132:
                continue
            if lower**(quotient-10) > 2**(4*64*132):
                continue
            if abs(remainder) > 132 and 2**(4*64*(abs(remainder)-132)) > upper**5:
                continue
            totals["possible"] += 1
            control = ratio_control(v, a, quotient, remainder)
            totals["constructed"] += control
            t = q.high_sign(v, a%2)
            for p in primes:
                x = pow(2, a, p)
                if (x**4+t*x**3+v*x**2+1)%p == 0:
                    break
            else:
                surviving.append((stage, a, v, control))
    print("joint row counts", dict(totals), "TF17 by stage",
          dict(Counter(stage for stage, *_ in surviving)))
    print("joint ratio examples", [label for label in surviving if label[-1]])


def joint_bounds():
    pairs = []
    # q and r here are the nearest quotient and signed remainder of 2^s / a.
    for s in range(28, 52):
        m = 2**s
        maximum = (2*m+START)//(2*START)
        assert 16*(154+END//2) < 16*START
        assert 16*154+8*(END//2)+33*maximum < 16*START
        if s >= 39:
            assert (2*m+END)//(2*END) > 3404
            continue
        possible = set()
        for quotient in range(1, maximum+1):
            lo = max(START, (m-152+quotient-1)//quotient)
            hi = min(END, (m+152)//quotient)
            possible.update(range(lo, hi+1))
        assert all(abs(m-a*((2*m+a)//(2*a))) <= 152 for a in possible)
        pairs.extend((s, a) for a in sorted(possible))
        print("joint stage, potential exponents", s, len(possible))
    print("joint exclusions through 51, q max", maximum)
    assert len(pairs) == 19
    joint_rows(pairs)


def price():
    samples, fixed, handoff = measured.read()
    raw, counts = next((n, c) for mode, bits, n, c in loads(measured.CACHE.read_text())
                       if (mode, bits) == measured.KEY)
    assert raw == 109970845 and sum(counts) == 15993105
    plan = measured.frozen_plan(counts)
    primary = mean(samples[1])
    proof = mean(samples[0])*33/28
    slots = sum(entry[2] for entry in plan)
    for ns in (.8, 1):
        baseline = measured.forward(plan, ns, (primary, fixed, handoff))
        release = finish = D(0)
        previous = 0
        for depth, end, amount, _ in plan:
            setup, slope = measured.fifo.publication(depth, ns)
            release += setup+slope*(end-previous)
            finish = max(finish, release)+amount*(4*q.last(end-1)-1-31)*primary
            previous = end
        floor = (finish+fixed-31*proof+slots*handoff)/q.YEAR
        assert 0 <= baseline-floor <= 31*(primary*slots+proof)/q.YEAR+D("1e-25")
        print("ns, old years, floor, days saved, %, speedup", ns, *(
            round(value, 12) for value in (baseline, floor, (baseline-floor)*D("365.25"),
                                          100*(1-floor/baseline), baseline/floor)))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 52
        physical()
        joint_bounds()
        check_interpolation()
        tiny_quotients()
        price()
