"""Compress the truncated primitive projection on the raw geometric draws."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
from math import ceil, gcd, isqrt, lcm, prod
from random import Random
from sys import argv

from flint import fmpz

from prime_near_affine_trials import R, WORD, check_root, wrap_line
from prime_near_parity_budget import ANNUAL, RISK, proof_time
from prime_near_raw_series import SCALE, aligned, certificate, lengths
from structure import primes_through
from theta_decode import Field


BOUND = 2**31
LIMIT = 2**18
UNIT = 2**60
LINES = lengths(2, 24)
SLOTS = sum(LINES)
ROUNDING = D(2)**-1700
INCIDENCES = 4_000_000


def ceil_div(a, b):
    return (a+b-1)//b


def weights():
    f = bytearray(LIMIT+1)
    f[1] = 1
    for p in primes_through(LIMIT):
        if p % 8 in (1, 7):
            for i in range(LIMIT//p, 0, -1):
                if f[i]:
                    f[i*p] = 2*f[i]
    mass = 0
    for i in range(1, LIMIT+1):
        mass += f[i]
        assert mass <= (i+1)//2
    # Sum above LIMIT, by partial summation of the odd-character majorant.
    tail = [0]*(LIMIT+1)
    tail[LIMIT] = ceil_div((2*LIMIT+1-2*mass)*UNIT, 2*LIMIT**2)
    for i in range(LIMIT, 0, -1):
        tail[i-1] = tail[i]+ceil_div(f[i]*UNIT, i*i)
    print("prefix mass", mass, "Euler upper", float(D(tail[0])/UNIT))
    return f, tail


def cantelli(mean, variance, cap):
    assert mean < cap
    return variance/(variance+(D(cap)-mean)**2)


def size_caps():
    f, tail = weights()
    small = [d for d in range(1, 250) if f[d]]
    naive = sum(F(f[lcm(a, b)], lcm(a, b)**2) for a in small for b in small)
    grouped = Counter()
    for a in small:
        for b in small:
            g = gcd(a, b)
            grouped[g] += F(f[g]*f[a//g]*f[b//g], (a*b//g)**2)
    assert sum(grouped.values()) == naive
    print("lcm check", len(small)**2, float(naive))
    best = None
    for j in range(10, 17):
        k = 2**j
        prefix = sum(bool(x) for x in f[:k+1])
        mean = D(prefix)+D(SLOTS)*tail[k]/UNIT+ROUNDING
        subtotal = sum(ceil_div(f[g]*tail[k//g]**2, g*g) for g in range(1, k+1) if f[g])
        second = D(subtotal)/UNIT**2+D(tail[k])*tail[0]**2/UNIT**3
        variance = SLOTS*second+ROUNDING
        cap = ceil(mean+(999*variance).sqrt())
        assert cantelli(mean, variance, cap) <= D(".001")
        print("distinct", k, prefix, float(mean), float(variance), "cap", cap)
        if best is None or cap < best[0]:
            best = cap, k, mean, variance
    cap, k, mean, variance = best
    assert cap <= 4096
    coarse = cantelli(D(10262)+D(2*SLOTS)/10262+ROUNDING,
                      D(12*SLOTS)/10262+ROUNDING, 65536)
    distinct = cantelli(mean, variance, 4096)
    euler = D(tail[0])/UNIT
    incidence_mean = SLOTS*(euler-1)+ROUNDING
    incidence_var = SLOTS*(euler**3-1)+ROUNDING
    incident = cantelli(incidence_mean, incidence_var, INCIDENCES)
    assert incident < D(".0001")
    print("best", k, "4096 risk", float(distinct), "coarse 65536", float(coarse))
    print("incidences", float(incidence_mean), float(incidence_var), "loss", float(incident))
    return distinct, incident, incidence_mean, f, tail[LIMIT]


def filtered(f, omitted):
    primes = [q for q in primes_through(1093) if q % 8 in (1, 7)]
    assert len(primes) == 87 and prod(primes)**2 < 2**1479
    wheel = F(1)
    weights = [a*UNIT for a in f]
    for q in primes:
        keep = q*q-2*q+2
        wheel *= F(keep, q*q)
        for d in range(q, LIMIT+1, q):
            if weights[d]:
                weights[d] = ceil_div(weights[d]*q*q, keep)
    tail = [0]*(LIMIT+1)
    tail[LIMIT] = ceil_div(omitted*wheel.denominator, wheel.numerator)
    for d in range(LIMIT, 0, -1):
        tail[d-1] = tail[d]+ceil_div(weights[d], d*d)
    keep = D(wheel.numerator)/wheel.denominator

    def bounds(k, n):
        prefix = sum(bool(v) for v in f[:k+1])
        first = D(prefix)+n*keep*tail[k]/UNIT
        second = tail[0]**2*tail[k]
        second += sum(ceil_div(weights[g]*tail[k//g]**2, g*g)
                      for g in range(1, k+1) if weights[g])
        return first, n*keep*second/UNIT**3

    def cap(rows):
        mean = sum(row[0] for row in rows)+D(2)**-145
        variance = sum(row[1] for row in rows)+D(2)**-145
        limit = ceil(mean+(999*variance).sqrt())
        assert cantelli(mean, variance, limit) < D(".001")
        return limit, float(mean), float(variance)

    choices = (4096, 6144, 8192, 10240, 12288, 16384)
    best = min((cap([bounds(k, SLOTS)]), k) for k in choices)
    calls = cap([bounds(max(1, isqrt(16*n//25)), n) for n in LINES])
    assert best[0][0] <= 2560 and calls[0] < 9000
    print("wheel", float(keep), "product bits", (prod(primes)**2).bit_length(),
          "best cap and K", best, "line cap", calls)
    return calls[0]


def lifted_roots(p):
    r = int(fmpz(2).sqrtmod(p))
    r += p*((2-r*r)//p*pow(2*r, -1, p) % p)
    m = p*p
    assert r*r % m == 2
    inv_scale = pow(2, -166094356, m)
    base = (7*pow(2, 2045, m)+3) % m
    return [((sign*r-1)*inv_scale-base)*pow(6, -1, m) % m for sign in (-1, 1)]


def dispatch():
    rng = Random(208)
    primes = [7, 17, 23, 31, 41, 47]
    for width in (16, 24, 30, 31):
        p = 2**width-1
        while p % 8 not in (1, 7) or not fmpz(p).is_prime():
            p -= 2
        primes.append(p)
    stats = Counter()
    for p in primes:
        m = p*p
        roots = lifted_roots(p)
        assert roots[0] != roots[1]
        for root in roots:
            value = 1+pow(2, 166094356, m)*(7*pow(2, 2045, m)+3+6*root)
            assert (value*value-2) % m == 0
            sizes = (257, 1024, 2**24-1) if p >= 47 or "--full" in argv else (257, 1024)
            for n in sizes:
                step = rng.randrange(R) | 1
                for rank in (0, n-1, None):
                    if rank is None:
                        start = rng.randrange(R)
                    else:
                        hit = root+m*rng.randrange(R//m)
                        start = (hit-rank*step) % R
                    line = wrap_line(start, step, R, n)
                    check_root(start, step, R, n, line, m, root, WORD, stats)
    print("squared rotations", dict(stats))


def toy():
    top = 40000
    primes = primes_through(isqrt(top))
    counts = Counter()
    primitive = Counter()
    for x in range(1, isqrt(top)+1):
        for y in range(1, isqrt((top-x*x)//3)+1):
            n = x*x+3*y*y
            counts[n] += 1
            primitive[n] += gcd(x, y) == 1
    labels = range(7, top+1, 24)
    shared = {1}
    for n in labels:
        terms = [1]
        for p in primes:
            if n % (p*p) == 0:
                terms.extend([p*d for d in terms])
        shared.update(terms)
    stats = Counter()
    exact = {}
    for n in labels:
        terms = [d for d in shared if n % (d*d) == 0]
        bit = sum(counts[n//(d*d)] for d in terms) % 2
        assert bit == primitive[n] % 2
        exact[n] = bit
        for name, keep in (("ordinary", {1}), ("singles", {1, *primes}), ("clipped", set(range(32)))):
            value = sum(counts[n//(d*d)] for d in terms if d in keep) % 2
            stats[name] += value != bit
    assert min(stats.values()) > 0
    field = Field(8)
    generator = field.generator()
    for first in range(0, len(labels), 127):
        word = direct = 0
        for i, n in enumerate(labels[first:first+127]):
            tag = field.power(generator, i)
            direct ^= tag*exact[n]
            for d in shared:
                if n % (d*d) == 0:
                    word ^= tag*(counts[n//(d*d)] % 2)
        assert word == direct
    print("ordinary controls", len(labels), "dilates", len(shared), "errors", dict(stats))


def pell():
    seen = {}
    hits = 0
    for k in range(6, 13):
        for ell in range(7*2**(k-3)+1, 2**k, 2):
            norm = ell*ell-2
            for q in range(3, ell, 2):
                if norm % (q*q) == 0:
                    residual = norm//(q*q)
                    assert (k, residual) not in seen
                    seen[k, residual] = ell
                    hits += 1
    assert 3**2-7*1**2 == 45**2-7*17**2 == 2
    print("Pell nontrivial square hits", hits, "wide repeat", 3, 45)


def wheel_control():
    primes = [7, 17, 23, 31]
    totals = Counter()
    for ell in range(21, 4096, 24):
        n = ell*ell-2
        simple = [q for q in primes if n % q == 0 and n % (q*q)]
        if not simple:
            continue
        terms = [1]
        for q in primes:
            if n % (q*q) == 0:
                terms.extend([q*d for d in terms])
        for d in terms:
            value = n//(d*d)
            count = 0
            for y in range(1, isqrt(value//3)+1):
                square = value-3*y*y
                count += isqrt(square)**2 == square
            totals["discarded"] += 1
            if count % 2:
                assert len(simple) == 1 and isqrt(n//simple[0])**2*simple[0] == n
                totals["exceptions"] += 1
    assert totals["discarded"] and totals["exceptions"]
    print("wheel toy", dict(totals))


def prices(abort, incidence_mean, calls=None):
    b = D(BOUND)
    assert D("4.144")/b.sqrt() < D(".0005")
    crossing = SLOTS*(D(2)**-63+D(2)**-1945)
    medium = SLOTS*(D("1.003")/(b*b.ln())+D(2)**-49)
    extreme = SLOTS*D(2)**-60
    gross, _ = certificate(aligned(LINES, "raw"))
    budget = D(gross)/SCALE-RISK-D(".0001")*len(LINES)-D(".5")
    remaining = budget-crossing-medium-extreme-abort-D(2)**-12
    assert remaining > D(".01")
    print("tails", float(crossing), float(medium), float(extreme), "giant budget", float(remaining),
          "per slot", float(remaining/SLOTS))
    active = ceil(2**16+D(".5005")*b/(16*D(2).ln()))
    proposals = ceil(2**12*(incidence_mean+D(2*active*sum(n*n for n in LINES))/WORD))
    fixed = D(1060)*len(LINES)+D(".0010003")*SLOTS+80+7200
    fixed += len(LINES)*(b*D("5e-9")+active*D("12e-6"))
    fixed += proposals*D(".25e-6")+D(".001")*INCIDENCES
    if calls:
        fixed += 87*SLOTS*D(".25e-6")
    print("active", active, "visits", proposals, "fixed", float(fixed))
    for ms in (0, 1):
        available = ANNUAL-fixed-proof_time(ms, 1)
        assert available > 0
        print("clock", ms, float(available), float(available/SLOTS),
              "per coefficient", float(available/(calls or 4096*len(LINES))))


if __name__ == "__main__":
    toy()
    pell()
    wheel_control()
    dispatch()
    distinct, incident, incidence_mean, f, omitted = size_caps()
    prices(distinct+incident, incidence_mean)
    calls = filtered(f, omitted)
    prices(D(".002")+incident+D(87*SLOTS)/R, incidence_mean, calls)
