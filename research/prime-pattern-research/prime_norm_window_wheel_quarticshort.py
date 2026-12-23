"""Witness determinants, exact short-order support and sieve cost ceilings."""

from collections import Counter, defaultdict
from functools import cache
from math import e, exp, gcd, isqrt, lcm, log, log2, prod

from flint import fmpz, fmpz_mat, fmpz_poly

from prime_norm_window_wheel_quarticorbit import CEILING, PERIOD, ROWS, band, q, wheel


LIMIT = 2048
CUTOFF = 1 << 56


def sign(v):
    return q.high_sign(v, 0)


def cyclotomic_values():
    # Multiplicative inversion of |(-2)^d-1| = product_{m|d} |Phi_m(-2)|.
    values = [abs((-2)**d-1) for d in range(LIMIT+1)]
    for d in range(1, LIMIT+1):
        for multiple in range(2*d, LIMIT+1, d):
            values[multiple], rem = divmod(values[multiple], values[d])
            assert not rem
    return values


def power_sums(coeff):
    # Newton identities, coefficients in descending order after the leading 1.
    degree = len(coeff)
    sums = [degree]
    for k in range(1, degree):
        sums.append(-k*coeff[k-1]-sum(coeff[j-1]*sums[k-j] for j in range(1, k)))
    return sums


def norms(v):
    # Characteristic polynomials for roots, inverses and unordered pair products.
    s = sign(v)
    a = power_sums([s, v, 0, 1])
    b = power_sums([0, v, s, 1])
    pairs = power_sums([-v, -1, 2*v-1, -1, -v, 1])
    for d in range(4, LIMIT+1):
        a.append(-s*a[-1]-v*a[-2]-a[-4])
        b.append(-v*b[-2]-s*b[-3]-b[-4])
        if d >= 6:
            pairs.append(v*(pairs[-1]+pairs[-5])+pairs[-2]+pairs[-4]
                         -(2*v-1)*pairs[-3]-pairs[-6])
    return [2-x-y+z for x, y, z in zip(a, b, pairs, strict=True)]


@cache
def determinant(v, j, u):
    # Columns multiply the basis 1,Y,Y^2,Y^3 by Y modulo the monic quartic.
    y = fmpz_mat([[0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, -v], [0, 0, 1, -sign(v)]])
    matrix = y**j * ((-2)**max(-u, 0)) - y**0 * ((-2)**max(u, 0))
    result = int(matrix.det())
    assert 0 < abs(result) <= 1 << (4+6*j+4*abs(u))
    return result


def witnesses(d, a):
    width = isqrt(d)
    radius = d//(width+1)
    for j in range(1, width+1):
        u = j*a % d
        if u <= radius:
            yield j, u
        if d-u <= radius:
            yield j, u-d


@cache
def pair_resultant(v, w, h):
    c = (-2)**h
    f = fmpz_poly([1, 0, v, sign(v), 1])
    other = fmpz_poly([1, 0, w*c*c, sign(w)*c**3, c**4])
    result = int(f.resultant(other))
    assert 0 < abs(result) < 1 << (16*h+49)
    return result


def direct_checks(phi, selected):
    stats = Counter()
    primes = [p for p in q.primes_to(257) if p >= 5]
    assert primes[-1] == 257
    for p in primes:
        orbit = [1]
        while (y := -2*orbit[-1] % p) != 1:
            orbit.append(y)
        d = len(orbit)
        assert phi[d] % p == 0
        hits = defaultdict(list)
        for v in q.VS:
            found = Counter()
            s = sign(v)
            for a, y in enumerate(orbit):
                if (y**4+s*y**3+v*y*y+1) % p:
                    continue
                hits[a].append(v)
                relations = list(witnesses(d, a))
                assert relations
                stats["roots"] += 1
                stats["negative needed"] += all(u < 0 for _, u in relations)
                stats["ramified hits"] += (4*y**3+3*s*y*y+2*v*y) % p == 0
                found[relations[0]] += 1
            assert bool(found) == (selected[v][d] % p == 0)
            stats["prime rows"] += 1
            for (j, u), count in found.items():
                assert determinant(v, j, u) % (p**count) == 0
                stats["shared"] += count > 1
        for a, labels in list(hits.items()):
            for h in range(5):
                for v in labels:
                    for w in hits.get((a+h) % d, []):
                        if h or v != w:
                            assert pair_resultant(v, w, h) % p == 0
                            stats["paired"] += 1
    print("direct", dict(stats), "distinct resultants", pair_resultant.cache_info().currsize)
    assert min(stats[k] for k in ("negative needed", "ramified hits", "shared", "paired"))


def possible_orders(v, phi, values):
    for d in range(1, LIMIT+1):
        if d <= 32 or d in (127, 256, 511, 1024, LIMIT):
            assert values[d] == determinant(v, d, 0)
        assert values[d]
        common = gcd(phi[d], values[d])
        # Primes dividing d cannot exceed the pre-existing sieve ceiling.
        while (factor := gcd(common, d)) > 1:
            common //= factor
        if common > CEILING:
            yield d, common


def error_at(ceiling, orders, weights):
    # Charge each possible short-order prime even when some roots miss the wheel.
    bounds = []
    for v, parity in ROWS:
        c = max(weights[v, parity, PERIOD])
        cost = 0.
        for d, common in orders[v]:
            remaining = common
            cap = 4*c/d
            while remaining > ceiling:
                cost += cap**2/(2*(1-cap)) if cap < 1 else float("inf")
                remaining //= ceiling+1
        high = 4*c/(LIMIT+1)
        bounds.append((cost+high/(2*e*(1-high)), cost, high, v, parity))
    print("cut, max abs product error, short log debit, long q bound, v, parity",
          ceiling, max(bounds), "rows within .01", sum(row[0] < .01 for row in bounds))


def resolved_orders(large):
    for d, v, common in large:
        # Every prime divisor still present has exact order d and is 1 mod d.
        for k in range(1, CEILING//d+1):
            candidate = k*d+1
            while common % candidate == 0:
                common //= candidate
            if common <= CEILING:
                break
        if common > CEILING:
            root = isqrt(common)
            if root*root == common:
                common = root
            assert common > CEILING and fmpz(common).is_prime(), (d, v, common)
            yield d, v, common


def measured_rates(d, v, p, weights):
    step = lcm(d, 2)
    g = gcd(step, PERIOD)
    y = pow(-2, q.START, p)
    strikes = set()
    for j in range(step):
        if (y**4+sign(v)*y**3+v*y*y+1) % p == 0:
            strikes.add(j)
        y = -2*y % p
    assert strikes and y == pow(-2, q.START, p)
    for b in range(2):
        rates = weights[v, b, g]
        estimate = sum(rates[j % g] for j in strikes if j % 2 == b)/step
        allowed = [i for i, w in enumerate(weights[v, b, PERIOD]) if w]
        length = lcm(PERIOD, step)
        exact = sum(j % step in strikes for i in allowed for j in range(i, length, PERIOD))
        total = len(allowed)*length//PERIOD
        assert abs(estimate*total-exact) < 1e-8
        yield b, exact/total


def refined_error(large, weights):
    rates = defaultdict(list)
    records = list(resolved_orders(large))
    for d, v, p in records:
        for b, rate in measured_rates(d, v, p, weights):
            rates[v, b].append(rate)
    print("resolved (order, multiplier, prime)", records)
    print("unique primes, distinct pairs", len({p for _, _, p in records}), len(records))
    print("short positive rates", sum(x > 0 for row in rates.values() for x in row),
          "maximum", max(x for row in rates.values() for x in row))
    bounds = []
    for v, b in ROWS:
        row = rates[v, b]
        local = prod(1-x for x in row)
        linear = exp(-sum(row))
        cap = 4*max(weights[v, b, PERIOD])/(LIMIT+1)
        delta = cap/(2*(1-cap))
        # Maximize A exp(-s) - B exp(-(1+delta)s) over s >= 0.
        s = max(0., log((1+delta)*local/linear)/delta) if local else 0.
        error = linear*exp(-s)-local*exp(-(1+delta)*s)
        bounds.append((error, linear-local, local*delta/e, v, b))
    print("all-linear, short only, exact short + linear long, v, parity", max(bounds),
          "worst short in isolation", max(row[1] for row in bounds),
          "worst exact-short", max(row[2] for row in bounds),
          "all-linear within .01", sum(row[0] < .01 for row in bounds))


def support():
    weights = wheel()
    print("wheel extremes", min(max(weights[v, b, PERIOD]) for v, b in ROWS),
          max(max(weights[v, b, PERIOD]) for v, b in ROWS))
    phi = cyclotomic_values()
    selected, orders = {}, {}
    for v in q.VS:
        values = norms(v)
        selected[v] = values[:257]
        orders[v] = list(possible_orders(v, phi, values))
    direct_checks(phi, selected)
    large = [(d, v, g) for v in q.VS for d, g in orders[v]]
    print("orders checked", LIMIT*len(q.VS), "potential large divisors", len(large),
          "above TF56", sum(g > CUTOFF for _, _, g in large),
          "largest bits", max((g.bit_length() for _, _, g in large), default=0))
    print("first possible", sorted(large)[:8])
    print("prime common divisors", sum(bool(fmpz(g).is_prime()) for _, _, g in large))
    for ceiling in (CEILING, CUTOFF):
        error_at(ceiling, orders, weights)
    refined_error(large, weights)


def cost():
    # Pi(2^k) <= 2^(k-1), counting all odd numbers and the prime 2.
    lengths = [(end-start)*4096 for start, end in zip([0]+band.ENDS[:-1], band.ENDS, strict=True)]
    assert len(lengths) == 20 and sum(lengths) == 418*4096
    def saved(length, k):
        return length*(1 << (k-1)) + length*(length**2-1)/(6*k)

    seconds = [min(saved(length, k) for k in range(2, 40))*.8e-9 for length in lengths]
    print("saved seconds, first release and all", seconds[0], sum(seconds),
          "days", sum(seconds)/86400, "fraction CPU", sum(seconds)/(95259.21*31557600),
          "us per primary square", sum(seconds)*1e6/788756599063892)
    total = 0
    for t in range(1, 1501):
        shell = (2*t+1)*(4+6*t) + 4*t*(t+1)
        shell += 2*((t-1)*(4+4*t)+3*t*(t-1))
        assert shell == 30*t*t+12*t-4
        total += shell
        assert total == t*(10*t*t+21*t+7)
    for d in (LIMIT, max(lengths), 1 << 21):
        t = isqrt(d)
        bound = (t*(10*t*t+21*t+7)/d**2+30/t+6/t**2)*4/log2(CUTOFF)
        print("D, upper second moment per c^2 above TF56 for d>D", d, bound)


if __name__ == "__main__":
    support()
    cost()
