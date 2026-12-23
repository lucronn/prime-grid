"""Check short doubling periods and an archive cost bound from published totals."""
from decimal import Decimal
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from json import loads
from math import expm1, isqrt, log1p, prod, sqrt
from pathlib import Path
from time import process_time

HERE = Path(__file__).resolve().parent


def doubling(p):
    assert all(p % j for j in range(2, isqrt(p)+1))
    orbit = [1]
    u = 2
    while u != 1:
        orbit.append(u)
        u = 2*u % p
    assert (p-1) % len(orbit) == 0
    return orbit


def small_checks():
    for p, expected in ((7, True), (23, False), (31, True), (43, False)):
        orbit = doubling(p)
        d = len(orbit)
        modulus = (1 << p)-1
        period = sum(1 << j for j in orbit)
        assert sum(pow(4, j, modulus) for j in orbit) % modulus == period
        assert prod(1+(1 << j) for j in orbit) % modulus == 1
        assert (modulus-1) % ((1 << d)-1) == 0
        assert pow(2, modulus, modulus) == 2
        assert pow(period, 1 << d, modulus) != period
        lucas = 4
        for _ in range(p-2):
            lucas = (lucas*lucas-2) % modulus
        powered = pow(period, modulus, modulus)
        assert (powered == period) == (lucas == 0) == expected
        if p == 43:
            assert modulus % 431 == 0 and modulus % 430 == 87
            assert period % 431 == 294 and powered % 431 == pow(294, 87, 431) == 114
        print("p, d, period, square, after d squares, Mth power",
              p, d, period, period*period % modulus, pow(period, 1 << d, modulus), powered)

    # A unit over the unramified quadratic extension with w^2+w+1=0.
    # w is the Teichmuller part of w+2 and also of 3*w+4.
    def multiply(x, y, m):
        a, b = x
        c, e = y
        return (a*c-b*e) % m, (a*e+b*c-b*e) % m

    for p in (7, 23, 31, 43):
        m = 1 << (p+1)
        for x in ((2, 1), (4, 3), (6, 5)):
            power = x
            for _ in range(p):
                power = multiply(power, power, m)
            assert power == multiply((0, 1), (0, 1), m)


def archive_example():
    archive = HERE / "grid_census_20261219"
    page = "rows412336771.csv"
    manifest = loads((archive / "manifest.json").read_text())
    raw = decompress((archive / (page+".gz")).read_bytes())
    assert sha256(raw).hexdigest() == manifest[page]["sha256"]
    p = 415365721
    assert b"\r\n415365721,76," in raw
    orbit = doubling(p)
    d = len(orbit)
    assert d == 330 and orbit[165] == p-1
    assert d*(d-1)//2 < p
    print("Archived p, order, folded order, terms in square difference",
          p, d, d//2, d*(d-1)//2)


def schedule():
    # These are aggregate inputs from grid_census_orbit.md and grid_census.md.
    total, single, sum_cycles = 2_329_806, 1_288_688, 30_467_321
    multiple = total-single
    cycles = sum_cycles-single
    required = 2_032_615
    half_min = (332_192_807-1)//2
    source = HERE.parents[1] / "broad-screen" / "cuda" / "summary.json"
    plan = loads(source.read_text(), parse_float=Decimal)
    sample, = [r for r in plan["trials"]
               if r["exponent"] == 337223773 and r["plan"] == plan["fastest"]]
    step = Fraction(sum(sample["seconds"]))/4096
    budget = 365*86400/step

    # At most this many cycles can belong to any k selected candidates,
    # since every omitted multi-cycle label needs at least two.
    def lower(k):
        if k <= multiple:
            return Fraction(half_min*k*k, cycles-2*(multiple-k))
        return half_min*(k-multiple+Fraction(multiple*multiple, cycles))

    lo, hi = 0, total
    while hi-lo > 1:
        mid = (lo+hi)//2
        if lower(mid) <= budget:
            lo = mid
        else:
            hi = mid
    assert lower(lo) <= budget < lower(hi)
    best14 = 0.00062334/100
    ceiling = -expm1(log1p(-best14)*lo/14)
    root_steps = sqrt(half_min)*(required-multiple+multiple*sqrt(multiple/cycles))
    print("Yearly step budget, maximum labels, odds ceiling in percent",
          int(budget), lo, 100*ceiling)
    print("Minimum T4-years for one step per folded position, square-root cost",
          float(lower(required)/budget), root_steps/float(budget))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    small_checks()
    archive_example()
    schedule()
    print("CPU seconds", process_time()-start)
