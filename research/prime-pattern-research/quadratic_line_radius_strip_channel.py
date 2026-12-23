"""Exact conditional-mean operators for signed sieve hits and repaired digits."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd, isqrt, lcm

from flint import ctx, fmpz

from quadratic_line_radius_moments import response_prices
from quadratic_line_radius_strip import P as FLOOR
from quadratic_line_radius_strip_repair import N


CAP = F("2.75e-6")
SLOW = F(".76936610783466391126")
SHIGH = F(".76936610783466391131")
TOTAL = 5*N


def contraction(q, n):
    if n >= q:
        return F(1)
    clear = F(n-1, q)*(1+F(2*(n-2), q-n))
    return min(F(1), F(2, q)+F(q-2, q)*clear)


def channel(q, roots, n, target, stats):
    """Return the scaled Gram operator and the uniform input alphabet."""
    allowed = [i for i in range(q) if i not in roots]
    size = len(allowed)
    fibers = defaultdict(Counter)
    for j, x in enumerate(allowed):
        for b in range(q):
            events = []
            for k in range(n):
                digit = (x+(k-target)*b) % q
                if digit in roots:
                    events.append((k, digit))
            fibers[tuple(events)][j] += 1
            stats["clear draws"] += 1

    total = {obs: sum(row.values()) for obs, row in fibers.items()}
    for obs, count in total.items():
        assert len(obs) <= 2
        expected = ((q-n)**2+n-2, q-n, 1)
        assert count == expected[len(obs)]
    assert len(fibers) == 1+2*(n-1)+(n-1)*(n-2)
    common = lcm(*total.values())
    clear = [[0]*size for _ in allowed]
    for obs, row in fibers.items():
        scale = common//total[obs]
        for i, x in row.items():
            for j, y in row.items():
                clear[i][j] += scale*x*y
    if any(size*clear[i][i] > q*common for i in range(size)):
        stats["clear leakage"] += 1
    den = q*q*common
    gram = [[(q-2)*v+2*q*common*(i == j) for j, v in enumerate(row)]
            for i, row in enumerate(clear)]
    assert all(sum(row) == den for row in gram)
    assert all(gram[i][j] == gram[j][i] for i in range(size) for j in range(size))
    return gram, den, allowed


def psd_on_centered(gram, den, eta):
    """Test the nonconstant subspace by a principal cofactor and Bareiss elimination."""
    size = len(gram)
    a, b = eta.numerator, eta.denominator
    defect = [[den*((i == j)*size*a+b-a)-b*size*entry
               for j, entry in enumerate(row)] for i, row in enumerate(gram)]
    assert all(sum(row) == 0 for row in defect)
    previous = 1
    for i in range(size-1):
        pivot = defect[i][i]
        assert pivot > 0
        for j in range(i+1, size-1):
            for k in range(i+1, size-1):
                value = pivot*defect[j][k]-defect[j][i]*defect[i][k]
                defect[j][k], remainder = divmod(value, previous)
                assert not remainder
        previous = pivot


def one_prime():
    stats = Counter()
    for q in (11, 13, 17, 23, 31):
        for n in (2, 3, 4):
            for target in range(n):
                gram, den, _ = channel(q, (1, q-1), n, target, stats)
                psd_on_centered(gram, den, contraction(q, n))
                stats["definite cofactors"] += 1
    assert stats["clear leakage"] > 0
    print("Single prime", dict(stats))


def apply(matrix, values):
    columns = list(zip(*values))
    return [[sum(x*y for x, y in zip(row, column)) for column in columns]
            for row in matrix]


def two_primes(a):
    x, p, q = 2**a, 17, 23
    m = x-1
    h = isqrt(x-2)//(p*q)+1
    while gcd(h, 6*p*q) != 1:
        h += 1
    period = p*q*h
    roots = {t: [j for j in range(t) if (m*m-x*(1+2*j)**2) % t == 0] for t in (p, q)}
    assert all(len(row) == 2 for row in roots.values())
    stats = Counter()
    ratios = []
    for target in range(4):
        gp, dp, rp = channel(p, roots[p], 4, target, stats)
        gq, dq, rq = channel(q, roots[q], 4, target, stats)
        if target == 0:
            counts = [[0]*len(rq) for _ in rp]
            for j in range(period):
                if j % p in roots[p] or j % q in roots[q]:
                    continue
                y = 2*j+1
                if y >= period:
                    y -= 2*period
                if y*y*x*2**54 >= m*m*(2**27-1)**2:
                    continue
                value = m*m-x*y*y
                prime = int(pow(2, (value-1)//4, value) == value-1)
                assert prime == int(fmpz(value).is_prime())
                counts[rp.index(j % p)][rq.index(j % q)] += prime
            total = sum(map(sum, counts))
            cells = len(rp)*len(rq)
            centered = [[cells*v-total for v in row] for row in counts]
            norm = sum(v*v for row in centered for v in row)
            assert norm > 0
        weighted = apply(apply(gp, centered), gq)
        dot = sum(v*w for row, other in zip(weighted, centered)
                  for v, w in zip(row, other))
        ratio = F(dot, dp*dq*norm)
        assert 0 < ratio <= max(contraction(p, 4), contraction(q, 4))
        ratios.append(float(ratio))
    print("Height, period, survivor slots, prime flags, variance ratios",
          a, period, cells*h, total, ratios)


def price(n):
    low, high = FLOOR/SHIGH, (FLOOR+F(1, 2**90))/SLOW
    eta = contraction(N, n)
    extra = eta*(CAP/low-1)
    target = F(1, 2)/(TOTAL*high)

    def short(t):
        return t < target and extra*t*(1-t) < (target-t)**2

    a, b = F(), target
    for _ in range(50):
        mid = (a+b)/2
        if short(mid):
            a = mid
        else:
            b = mid
    assert short(a) and not short(b)
    # Concavity of t + sqrt(extra*t*(1-t)) gives a single first crossing.
    limit = min(n, (CAP.denominator+CAP.numerator-1)//CAP.numerator)
    reach = (limit-limit*(limit-1)*CAP/2)/n
    required = max(TOTAL*a-(n-1)*F(1, 2), TOTAL*a*reach, (1+CAP)/(4*CAP))
    assert required >= TOTAL*(a-n*high)
    tenth = required > TOTAL/10
    assert tenth == (n <= 2**17)
    time = response_prices(TOTAL, 1)[-1]/required
    print("Width, eta, minimum zero fraction, actual reads, fraction, seconds per read",
          n, float(eta), float(a), float(required), float(required/TOTAL), float(time))


if __name__ == "__main__":
    ctx.threads = 1
    one_prime()
    for exponent in (17, 19):
        two_primes(exponent)
    for width_bits in range(12, 21):
        price(2**width_bits)
