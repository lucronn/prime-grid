"""Check alternating circle colors, engineered failures and physical risk prices."""

from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import product
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz, fq_default_ctx

from gfn_circle_minimum import depth, gaussian_prime
from gfn_single_tag import HEIGHT, LOSS, PANEL, TARGET, exact_retries, nominal


def direct(x):
    n = x*x+1
    return [a for a in range(2, x, 2) if isqrt(n-a*a)**2 == n-a*a]


def classify(x, coordinates, factors, counts):
    h = depth(x)
    n = x*x+1
    assert h >= 7 and n < 1 << (6*h-10)
    assert prod(p**e for p, e in factors) == n
    assert len(coordinates)+1 == prod(e+1 for p, e in factors)//2
    assert len(coordinates) == len(set(coordinates))
    mask = colors = 0
    for a in coordinates:
        assert 0 < a < x and a % 2 == 0 and isqrt(n-a*a)**2 == n-a*a
        mask ^= 1 << depth(a)
        colors ^= 1 << (depth(a) % 2)
    powers = sorted(e for p, e in factors)
    prime = powers == [1]
    assert (mask == 0) == prime
    assert colors.bit_count() % 2 == len(coordinates) % 2
    if not prime and colors == 0:
        assert max(powers) >= 6 or sum(e >= 2 for e in powers) >= 2
    if powers in ([1, 2], [1, 4], [1, 6]):
        repeated, = [p for p, e in factors if e > 1]
        start = 1+depth(gaussian_prime(repeated, x)[1])
        e = powers[-1]
        assert mask == (e ^ (e >> 1)) << start
        assert colors == (0 if e == 6 else 3)
    counts["inputs"] += 1
    counts["primes"] += prime
    counts["ordinary errors"] += not prime and len(coordinates) % 2 == 0
    counts["two-color errors"] += not prime and colors == 0
    counts["full errors"] += not prime and mask == 0
    counts["points"] += len(coordinates)
    return mask


def census():
    counts = Counter()
    start = process_time()
    for x in range(32_896, 65_537, 128):
        n = x*x+1
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        assert all(fmpz(p).is_prime() for p, e in factors)
        classify(x, direct(x), factors, counts)
        counts["positions"] += x//2-1
        for d in range(3, x+1, 2):
            counts["odd divisions"] += 1
            if n % d == 0:
                break
    assert 0 < counts["primes"] < counts["inputs"]
    print("Census", dict(counts), "CPU", round(process_time()-start, 4))


def series():
    field = fq_default_ctx(2, 4, "z")
    eta = field.gen()**3
    assert eta**5 == 1 and eta != 1
    weights = (field.one(), eta)
    limit = 4097
    delta = {i*i for i in range(1, 65, 2)}
    v = {i*i: weights[depth(i) % 2] for i in range(1, 65)}
    for j in range(limit+1):
        lhs = v.get(j, field.zero())
        if j % 4 == 0:
            lhs += eta*v.get(j//4, field.zero())**4
        assert lhs == int(j in delta)
    coefficient = [field.zero() for j in range(limit+1)]
    for b in delta:
        for a, w in v.items():
            if a+b <= limit:
                coefficient[a+b] += w
    for x in range(2, 65, 2):
        observed = coefficient[x*x+1]+weights[depth(x) % 2]
        expected = sum((weights[depth(a) % 2] for a in direct(x)), field.zero())
        assert observed == expected
    print("Quartic coefficients, packed targets", limit+1, 32)


def progression(exponent, seed):
    residue, period = 1, 6
    for p, e in seed:
        assert fmpz(p).is_prime()
        root = next(j for j in range(1, p) if pow(j, exponent, p) == p-1)
        power = p
        derivative = pow(exponent*root**(exponent-1), -1, p)
        for _ in range(1, e):
            correction = -((root**exponent+1)//power)*derivative % p
            root += power*correction
            power *= p
        assert (root**exponent+1) % power == 0
        d = root*pow(2, -32, power) % power
        residue += period*((d-residue)*pow(period, -1, power) % power)
        period *= power
    return residue, period


def orientations(x, seed):
    """Rotate X+i, once per copy of each chosen prime, fixing the residual."""
    points = set()
    for indices in product(*(range(e+1) for _, e in seed)):
        u, v = x, 1
        for (p, _), j in zip(seed, indices, strict=True):
            a, b = gaussian_prime(p, x)
            c, d = a*a-b*b, -2*a*b
            for _ in range(j):
                u, v = u*c-v*d, u*d+v*c
                assert u % p == v % p == 0
                u, v = u//p, v//p
        assert u*u+v*v == x*x+1 and u % 2 == 0 and v % 2
        assert abs(u) not in points
        points.add(abs(u))
    points.remove(x)
    return points


def engineered(exponent, r):
    counts = Counter()
    bases = set()
    for seed in ((), ((r, 2),), ((r, 4),), ((r, 6),), ((r, 2), (257, 2))):
        residue, step = progression(exponent, seed)
        for offset in range(4096):
            d = residue+offset*step
            assert d % 6 == 1
            x = (d << 32)**(exponent//2)
            n = x*x+1
            assert n.bit_length() < 700
            q, rem = divmod(n, step//6)
            assert rem == 0
            if any(n % p == 0 for p in range(2, 33)) or gcd(q, step//6) != 1:
                continue
            if fmpz(q).is_probable_prime() and fmpz(q).is_prime():
                break
        else:
            raise AssertionError((exponent, seed))
        points = orientations(x, seed)
        mask = classify(x, points, seed+((q, 1),), counts)
        bases.add(d)
        if len(seed) == 2:
            assert mask == 120
        print("Exponent, seed, D, offset, bits, mask", exponent, seed, d, offset,
              n.bit_length(), mask)
    assert counts["primes"] == 1 and counts["two-color errors"] == 2
    print("Engineered", exponent, dict(counts))
    return bases


def extra_prime():
    for offset in range(4096):
        d = 1003+6*offset
        x = (d << 32)**4
        n = x*x+1
        if any(n % p == 0 for p in range(2, 33)):
            continue
        if fmpz(n).is_probable_prime() and fmpz(n).is_prime():
            assert classify(x, [], [(n, 1)], Counter()) == 0
            print("Extra exponent-eight prime D, offset, bits", d, offset, n.bit_length())
            return d
    raise AssertionError("missing disjoint prime control")


def costs():
    assert exact_retries(1) == 8
    plain = 48*(1 << 22)-1
    mixed = HEIGHT-2-plain
    for m, t in PANEL:
        primary = mixed*m+plain*t+D("51851.492421711598")
        retry = 4625+D("1.05")*((1 << 20)*m+D("58.055971")+D("21.21948519")
                                 +3*D("32.161051"))
        yield primary+8*retry+10800+D("2911279.907665")


def projection():
    supply = 6_151_504
    step, stop = 1 << 23, 1 << 16
    indices = [k for k in range(512, stop) if fmpz(step*k+1).is_prime()]
    delta = sum(arb(1)/(k*(step*k+1)) for k in indices)+arb(1)/(step*(stop-1))
    assert delta < arb(1)/(step*511)
    sixth = delta/(1 << 128)
    print("Primes, square and sixth caps", len(indices), delta.str(15), sixth.str(15))
    risks = {"ordinary": supply*delta, "two marginal": supply*(delta/2+sixth),
             "two independent": supply*(delta**2/2+sixth),
             "previous": arb(supply)*55_532_140/(1 << 64)}
    assert risks["two marginal"] < arb(".0001")
    fixed = tuple(costs())
    print("Fixed seconds", fixed)
    for name, risk in risks.items():
        print(name, "list debit", risk.str(15))
        for density in ("1", ".99"):
            p = nominal(HEIGHT, 32)*arb(density)
            target = arb(str(TARGET))+risk
            rows = int(((1-target).log()/(1-p).log()).ceil().unique_fmpz())
            assert 1-(1-p)**(rows-1) < target < 1-(1-p)**rows and rows <= supply
            net = 1-(1-p)**rows-risk-arb(str(LOSS))
            assert net > arb(".5")
            print("Density, rows, net, s/input", density, rows, net.str(14),
                  *(round((31_557_600-bill)/rows, 9) for bill in fixed))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact checks")
    with ctx.workprec(192), localcontext() as context:
        context.prec = 55
        series()
        census()
        design = engineered(2, 41) | engineered(4, 41)
        test = engineered(8, 97)
        assert design & test == {67}
        assert extra_prime() not in design | test
        projection()
