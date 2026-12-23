"""Residual roots, label selection and finite charges for the mask at seven."""

from collections import Counter
from fractions import Fraction as F
from math import ceil, gcd, isqrt, log, prod

from quadratic_line_radius_strip_singular_grid_cmdebris import COUNTS, OMISSION
from quadratic_line_radius_strip_singular_grid_cmspinbudget import HEIGHT
from quadratic_line_radius_strip_singular_grid_cmspintail import factors

K = (HEIGHT-3)//2
WIDTH = 42000000
B = 1 << 17
M = WIDTH-75
U = M-2*B
SLOTS = sum(COUNTS[1:])


def cost(sizes, proof, debit, setup=1/24):
    """TF40. Reduce only the two variable parts, charging the shifts separately."""
    bits = 40
    active = ceil(2**(bits-7)+(2**(bits-1)+4.144*2**(bits/2))/((bits-5)*log(2)))
    chunks = [ceil(size/7000000) for size in sizes]
    micros = sum(2*n+1 for n in chunks)+2
    sieve = (micros*1e-6*active+1e-8*2**39+5e-8*(2*active+363*2.77)+1)/86400
    days = [(365-75-setup-sieve-pair)/24 for pair in proof]
    print("Chunks, micros, active, sieve, proof pair, allowance", chunks, micros, active, sieve, proof, days)
    for delta in (672, 1024):
        assert min(sizes) >= 4096*delta+1024
        value = 0.
        for group in reversed(range(5)):
            size = COUNTS[group+1]
            lower = .95*3.6999*size/(HEIGHT*log(2))
            pair = 1.05*(3.7003/(99999999*log(10)))**2*(size**2+3*size/.0665848**2)*(1+3e-12)
            rate = 1 if group == 0 else 40/49
            assert 4*value <= 3*rate
            raw = OMISSION[max(2, group+1)]*(39/40)**16*(288/delta)
            loss = raw*(1 if group == 0 else 22/21)*1.0023+2**-490
            value += (rate-value)*(lower-pair)-loss
        print("Delta, after acquisition, after all debits", delta, value-.002, value-.002-float(debit))


def denominator(bits):
    level = bits//2-512
    assert level < bits-128 and 1+level < 1 << 26
    return F(6232, 10000)*F(6931, 10000)*(level-20)/2


def check_bounds():
    d = K-WIDTH
    assert d > 2*WIDTH+7 and 3*(d-1) > HEIGHT
    assert 4*(U-128) > 2*M+14 and M+U-(HEIGHT+3)//4 == 492382
    assert 20+U//2 < U and U-40*2048 > 2048
    assert 17*23*31*41 > B
    support = 4/F(31415, 10000)*F(17, 16)*F(23, 22)*F(31, 30)
    assert support < F(1463, 1000)
    count = (WIDTH+1)//17
    # The convex chord for exp(sum 1/(p-1)) sharpens the averaged loss.
    lower_exp = sum(F(3**k, prod(range(1, k+1))) for k in range(16))
    assert 20 < lower_exp < lower_exp+F(3**16, prod(range(1, 17)))*2 < 22
    assert 1+F(count, B) < 20*(1-F(1, B))
    average = 1+7*(F(1, B)+F(WIDTH+2, 1 << 256))
    assert average < F(1000054, 1000000)
    prefix = sum(F(2, p**4-1) for p in range(17, 1025)
                 if p % 8 in (1, 7) and factors(p) == [(p, 1)])
    tail = F(2, 3*1024**3)/(1-F(1, 1025**4))
    mass = (prefix+tail)/(1-prefix-tail)
    assert mass < F(347, 10**7)
    level = M//2-512
    assert 2*level-M+46+2*26+1 <= -920
    unit = denominator(M)
    short = F(347, 10**7)*F(1463, 1000)*F(1000054, 1000000)/unit+F(1, 1 << 920)
    large = F(5, 3*B**3)+F(11, 1 << 128)+F(5, 1 << 256)
    smooth = F(4, 3*B**3)+F(1, 1 << 256)
    small_core = F(B*HEIGHT, 1 << 128)
    total = SLOTS*(short+large+smooth)+5*small_core
    control = SLOTS*F(2, 7**4)/unit
    assert total < F(957, 10**6) and control > F(1, 100)
    print("Support, average, Euler mass, denominator", *map(float, (support, average, mass, unit)))
    print("Short, large, intermediate, total, seven term without mask",
          *map(float, (SLOTS*short, SLOTS*large, SLOTS*smooth, total, control)))
    proof = [2*((HEIGHT+7*WIDTH+13)*.0066899224+(HEIGHT+19*WIDTH+38)*linear)
             *HEIGHT/332192847/86400 for linear in (0, .001)]
    cost((M+7, M), proof, F(957, 10**6))


def local_checks():
    stats = Counter()
    for p in (3, 5, 7, 11, 13, 17, 23, 31):
        for y in range(p):
            roots = [x for x in range(p) if (2*y*y-x*x) % p == 0]
            expected = 1 if y == 0 else 2*int(p % 8 in (1, 7))
            assert len(roots) == expected
            stats["roots"] += 1
            stats["wrong if y always a unit"] += expected != 2*int(p % 8 in (1, 7))
            if not y:
                continue
            for step in (p, p*p, p**3):
                roots = [a+t*step for a in roots for t in range(p)
                         if (2*y*y-(a+t*step)**2) % (p*step) == 0]
                assert len(roots) == expected
            for a in roots:
                quotients = [(2*y*y-(a+t*p**4)**2)//p**4 % p for t in range(p)]
                assert sorted(quotients) == list(range(p))
                stats["permutations"] += 1
        # Nonunit roots after one or two common p factors, including inert p.
        for y in (p, 2*p, p*p):
            for x in range(0, p*p, p):
                hit = (2*y*y-x*x) % p**4 == 0
                assert hit == ((2*(y//p)**2-(x//p)**2) % (p*p) == 0)
                stats["common"] += 1
    print("Local", dict(stats))


def signed_checks():
    for width in (20, 24):
        k = 3*width+10
        d = k-width
        scale = 1 << d
        stats = Counter()
        for lag in (2, 3):
            top = isqrt(8 << (2*lag+2))
            seen = set()
            for v in range(4):
                mask = {}
                for u in range(5):
                    y = scale*((2 << width)-105*u)
                    for i in range(-top-1, top+2):
                        b = 27+90*v+(i << (width-lag))
                        x = 1+(b << (d-1))
                        n = 2*y*y-x*x
                        assert (n > 0) == (abs(i) <= top)
                        if n <= 0:
                            continue
                        assert n not in seen and n % 8 == 7 and gcd(15, n) == 1
                        seen.add(n)
                        assert (n % 5 in (2, 3)) == (x % 5 in (0, 1, 4))
                        selected = n % 5 in (2, 3) and n % 7 != 0
                        assert mask.setdefault(i, selected) == selected
                        c = (n+1)//scale
                        assert c*scale == n+1
                        assert min(c % scale, -c % scale) > (c-1)//(scale-1)
                        stats["labels"] += 1
                        stats["kept"] += selected
                        stats["missing seven mask"] += n % 5 in (2, 3) and n % 7 == 0
                        stats["invalid selector"] += (x % 5 in (0, 2, 3)) != (n % 5 in (2, 3))
        print("Width", width, dict(stats))


if __name__ == "__main__":
    local_checks()
    signed_checks()
    check_bounds()
