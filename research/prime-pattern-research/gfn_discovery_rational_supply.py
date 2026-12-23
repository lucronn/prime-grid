"""Uniform counts of integral shift-four bases in a rational image."""

from fractions import Fraction
from itertools import product
from math import comb, gcd
from random import Random

from flint import arb, ctx, fmpz_mat, fmpz_poly

from structure import primes_through


WIDTH = 56_583_591_575 - 52_097_788_600
INPUT_BITS = 200
X = fmpz_poly([0, 1])


def balanced(n, parts):
    """Smallest sum of binomial counts with the given number of boxes."""
    quotient, extra = divmod(n, parts)
    return parts*comb(quotient, 2)+extra*quotient


def hierarchy(n, p, first):
    total = 0
    boxes = first
    while boxes < n:
        total += balanced(n, boxes)
        boxes *= p
    return total


def tree_bound(n, d, p, valuation):
    m = n//d-1
    count = min(d, valuation)
    branch = hierarchy(m+1, p, p+1)
    return min(hierarchy(n-m*t, p, p+1)+t*branch for t in range(count+1))


def factorial_bound(n, d, p):
    return d*hierarchy(n//d, p, p-1 if p == 3 else p)


def threshold(n, d, weight):
    """The penalty expressed in determinant bits per resultant bit is arbitrary."""
    assert n % d == 0 and weight >= 0
    m = n//d-1
    budget = 318*d+((d+1)**d-1).bit_length()
    lower = arb(factorial_bound(n, d, 2)-weight*budget)
    for p in primes_through(n)[1:]:
        fixed = factorial_bound(n, d, p)
        branch = hierarchy(m+1, p, p+1)
        best = max(fixed, hierarchy(n, p, p+1))
        for t in range(1, d+1):
            if weight*t+fixed >= best:
                break
            cost = hierarchy(n-m*t, p, p+1)+t*branch
            best = min(best, max(cost, fixed)+weight*t)
        lower += best*arb(p).log()/arb(2).log()
    upper = n*(arb(n).log()/arb(2).log()/2+(d-1)*INPUT_BITS)
    upper += d*m+d*m*(m+1)//2*(arb(WIDTH)/4).log()/arb(2).log()
    return lower-upper


def certificates():
    assert 16*56_583_591_575+1 < 2**(INPUT_BITS-159)
    margin = threshold(2_220_000, 2, 2_632_676_946)
    assert margin > 33_257_407_950
    print("Quadratic paired-input margin", margin.str(14))
    coverage(2, 1_110_000)
    # Independent reference points. Each penalty is verified directly.
    trials = ((3, 158844, 11680900, 11680460), (4, 43016, 722695, 722562),
              (5, 20090, 134417, 134352), (6, 12480, 44584, 44540),
              (8, 7440, 12347, 12318))
    for d, n, weight, previous in trials:
        margin = threshold(n, d, weight)
        other = threshold(n-d, d, previous)
        assert margin > 0 > other
        print("Degree, N, penalty, margins at N and N-d", d, n, weight,
              margin.str(12), other.str(12))
        coverage(d, n-1)
    for d in (10, 12, 16, 24, 32):
        n = d*((12000+d-1)//d)
        weight = n*n//(500*d)
        print("Stress d, N, penalty, margin", d, n, weight, threshold(n, d, weight).str(12))


def simultaneous_cap(d, count):
    """Upper tail after selecting a map from all allowed coefficient arrays."""
    u = arb(".586108")
    step = arb(count)/2**22
    assert (1+arb(34912)/(2**22-1))/2 < arb(".505")
    cost = (322*(d+1))*arb(2).log()+12*arb(10).log()
    # The upper endpoint increases with the true mean on [0, u*count].
    assert arb("1.01")*cost*u**2 < count*(1-u**2)
    variance = arb(".505")*count*(1-u**2)
    z = step*cost/3
    boundary = u*count+z+(z*z+2*variance*cost).sqrt()
    return min(count, int(boundary.floor().unique_fmpz()))


def coverage(d, count):
    quotas = (1_562_267, 1_578_064, 3_600_000)
    cap = simultaneous_cap(d, count)
    print("Degree, physical cap, survivor cap, maps for three raw quotas and two paid quotas",
          d, count, cap, [(q+count-1)//count for q in quotas],
          [(q+cap-1)//cap for q in quotas[:2]])
    late = arb(".101087296434")+arb(".008053088075")+arb(".00932001100056")
    marginal = arb("1.781072417990198")*79*(late+arb("1e-12")).exp()/(333192839-999742)
    tail = arb("1e-12")
    error = arb(256)/(2**55-1)
    target = arb(".5")+tail+error
    stressed = arb(".99")*marginal
    required = [int((target.log()/(1-rate).log()).ceil().unique_fmpz())
                for rate in (marginal, stressed)]
    print("First open survivor counts, maps for half", required,
          [(n+cap-1)//cap for n in required])
    for maps in ((1, 2) if d == 2 else (1,)):
        total = maps*cap
        hit = 1-(1-marginal)**total+tail+error
        stress_hit = 1-(1-stressed)**total+tail+error
        multiplier = (1-target**(arb(1)/total))/marginal
        union = (arb(".5")-tail)/(total*marginal)
        print("Maps, gross, stressed, 50% multipliers union and replacement", maps,
              hit.str(12), stress_hit.str(12), union.str(12), multiplier.str(12))
        if d == 2:
            assert hit < arb(".49")
        if d == 5:
            assert hit < arb(".01")


def masks(p, last):
    return [[x != 0, y != 0, (x+y) % p != 0, (x+last*y) % p != 0]
            for x, y in product(range(p), repeat=2)]


def screen_controls():
    """Two independent columns. Rows 0 and 3 coincide only in the first one."""
    first, second = masks(3, 0), masks(5, 2)
    paths = 0
    for subset in range(1, 16):
        indices = [i for i in range(4) if (subset >> i) & 1]
        t = len(indices)
        initial = Fraction(8*t, 15)
        means = [Fraction(4*sum(row[i] for i in indices), 5) for row in first]
        assert sum(means) == len(first)*initial
        v1 = sum((mean-initial)**2 for mean in means)/len(first)
        for row, mean in zip(first, means):
            finals = [sum(row[i] and other[i] for i in indices) for other in second]
            assert sum(finals) == len(second)*mean
            v2 = sum((final-mean)**2 for final in finals)/len(second)
            # Positive covariance off the diagonal costs at most one more diagonal.
            assert v1+v2 <= t-initial**2/t
            assert mean-initial <= Fraction(t, 3) and max(finals)-mean <= Fraction(t, 5)
            paths += len(finals)
    # Choose 16 of 32 independent fair survivors after seeing the screen.
    # A fixed 16-set at log cost 3 has Freedman cap floor(8+.5+sqrt(36.25)).
    cap = int((arb("8.5")+arb("36.25").sqrt()).floor().unique_fmpz())
    fixed, adaptive = [sum(comb(t, k) for k in range(cap+1, t+1)) for t in (16, 32)]
    assert cap == 14 and arb(fixed)/2**16 < arb(-3).exp() < arb(adaptive)/2**32
    print("Two-column paths, fixed and adaptive tail numerators", paths, fixed, adaptive)


def coefficient_det(a, c, d, m):
    n = d*(m+1)
    rows = []
    for j in range(m+1):
        base = a**j*c**(m-j)
        for i in range(d):
            row = base*X**i
            rows.append([row[k] for k in range(n)])
    return int(fmpz_mat(rows).det())


def valuation(number, p):
    assert number
    exponent = 0
    while number % p == 0:
        exponent += 1
        number //= p
    return exponent


def contents(a, c, d, p, inputs):
    """List all positive edge contents by substitution in the two charts."""
    pending = [(a, c, d, True, list(enumerate(inputs)))]
    paths = [0]*len(inputs)
    squares = nodes = multiple = 0
    while pending:
        first, second, parent, root, points = pending.pop()
        mass = 0
        for label in range(p+int(root)):
            if label == p:
                transform = [sum(poly[i]*(p*X)**(d-i) for i in range(d+1))
                             for poly in (first, second)]
                matched = [(k, (v//p, u)) for k, (u, v) in points if v % p == 0]
            else:
                transform = [poly(label+p*X) for poly in (first, second)]
                matched = [(k, ((u-label*v)//p, v)) for k, (u, v) in points
                           if (u-label*v) % p == 0]
            common = gcd(*(int(x) for poly in transform for x in poly.coeffs()))
            edge = valuation(common, p)
            if edge == 0:
                continue
            mass += edge
            squares += edge*edge
            nodes += 1
            multiple += edge > 1
            for k, _ in matched:
                paths[k] += edge
            left, right = (poly//(p**edge) for poly in transform)
            pending.append((left, right, edge, False, matched))
        assert mass <= parent
    return paths, squares, nodes, multiple


def examples(d, p):
    for power in (1, d, d+1):
        yield X**d, p**power, [p**power*j for j in range(-2*d, 2*d)]
    split = fmpz_poly([1])
    for i in range(d):
        split *= X-i
    for power in (1, 3):
        yield split, p**power, [p**power*j+j % min(d, p) for j in range(-2*d, 2*d)]


def controls(degrees):
    seed = Random(202612211981)
    identities = singular = cases = nodes = multiple = losses = 0
    failure = None
    for d in degrees:
        for sample in range(8):
            a, c = [fmpz_poly([seed.randint(-4, 4) for _ in range(d+1)]) for _ in range(2)]
            if sample == 0:
                a = c
            resultant = coefficient_det(a, c, d, 1)
            singular += resultant == 0
            for m in (1, 2, 3):
                assert abs(coefficient_det(a, c, d, m)) == abs(resultant)**comb(m+1, 2)
                identities += 1
        for p in (3, 5, 7, 11, 13):
            for poly, divisor, parameters in examples(d, p):
                # Under [u:v]=[t+1:t], t=v/(u-v), so t=0 maps to infinity.
                a = sum(poly[i]*(X-1)**(d-i) for i in range(d+1))
                c = divisor*(X-1)**d
                inputs = [(t+1, t) for t in parameters]
                outputs = [int(poly(t))//divisor for t in parameters]
                assert all(poly(t) == divisor*y for t, y in zip(parameters, outputs))
                if p == 3:
                    # Exercise the p=3 factorial bound only on eligible subgroups.
                    unit_offsets = [i for i in range(3) if all((y+i) % 3 for y in outputs)]
                    if unit_offsets:
                        offset = unit_offsets[0]
                        a += offset*c
                        outputs = [y+offset for y in outputs]
                paths, squares, active, thick = contents(a, c, d, p, inputs)
                resultant = coefficient_det(a, c, d, 1)
                cost = valuation(resultant, p)
                assert squares <= cost
                assert paths == [valuation(divisor, p)]*len(inputs)
                nodes += active
                multiple += thick
                for m in (1, 2, 3):
                    n = d*(m+1)
                    rows = [[y**j*u**i*v**(d-1-i) for j in range(m+1) for i in range(d)]
                            for (u, v), y in zip(inputs[:n], outputs[:n])]
                    det = abs(int(fmpz_mat(rows).det()))
                    cross = 1
                    for k, (u, v) in enumerate(inputs[:n]):
                        for s, t in inputs[:k]:
                            cross *= abs(u*t-v*s)
                    assert det*divisor**(m*n) == abs(resultant)**comb(m+1, 2)*cross
                    actual = valuation(det, p)
                    assert actual >= tree_bound(n, d, p, cost)
                    if p != 3 or all(y % p for y in outputs[:n]):
                        assert actual >= factorial_bound(n, d, p)
                    naive = hierarchy(n, p, p+1)
                    if actual < naive:
                        losses += 1
                        if failure is None:
                            failure = d, p, m, str(poly), divisor, actual, naive
                    cases += 1
    assert len(degrees) <= singular < identities//3
    assert multiple and losses
    print("Degrees, identities, singular pairs, evaluations, nodes, thick edges, losses, first failure",
          degrees, identities, singular, cases, nodes, multiple, losses, failure)


def convex_check():
    checks = 0
    for p in (2, 3, 5):
        for values in product(range(-2, 4), repeat=p+1):
            source = sum(values)
            if source < 1:
                continue
            out = sum(comb(z, 2)+hierarchy(z, p, p) for z in values if z > 0)
            received = sum(hierarchy(1-z, p, p) for z in values if z <= 0)
            assert out >= received+hierarchy(source, p, p+1)
            checks += 1
    print("Oriented convex checks", checks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with ctx.workprec(160):
        controls((2, 3, 4, 5))
        convex_check()
        screen_controls()
        certificates()
        controls((6, 8))
