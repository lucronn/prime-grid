"""Every signed offset at gap four, with a short Jacobi trace menu."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, gcd, isqrt, log, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_cmbulk import wheel_moment
from quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice import (
    D_BITS, HEIGHT, K, RATES,
)


MENU = (3, 5, 7, 11, 13, 17, 19, 23, 29, 37, 41, 43, 53, 61, 73, 97)
CHAINS = (
    (1,), (1, 2, 4), (1, 2, 3), (1, 2, 4, 5), (1, 2, 3, 6, 7),
    (1, 2, 4, 8), (1, 2, 4, 8, 9), (1, 2, 4, 5, 10), (1, 2, 3, 6, 12, 13),
    (1, 2, 3, 6, 7, 14), (1, 2, 3, 5, 10, 15), (1, 2, 4, 8, 16, 17),
    (1, 2, 4, 8, 9, 18), (1, 2, 3, 6, 12, 24), (1, 2, 4, 8, 16, 32),
)


def denominator(q):
    return (q-1)//4 if q % 4 == 1 else (3*q-1)//4


def symbol(q, n):
    value = pow(n, (q-1)//2, q)
    return 0 if not value else (1 if value == 1 else -1)*(-1)**(q//2)


def witnesses():
    for chain in CHAINS:
        assert len(chain) <= 6
        for i, v in enumerate(chain[1:], 1):
            assert any(v-a in chain[:i] for a in chain[:i])
    earlier = [2]
    fraction = F(1)
    for q in MENU:
        assert fmpz(q).is_prime()
        if q > 3:
            d = denominator(q)
            assert d in {row[-1] for row in CHAINS}
            assert 4*d+1 in (q, 3*q)
            for p in earlier:
                while d % p == 0:
                    d //= p
            assert d == 1
        earlier.append(q)
        signs = Counter(symbol(q, 2-x*x) for x in range(q))
        units = q-2 if q % 8 in (1, 7) else q
        assert signs[0] == q-units and signs[1] == (units-1)//2
        fraction *= F(signs[1], units)
    for lag in (19, 20, 21):
        for v in (0, 1):
            start = 1+(27+90*v)*pow(2, D_BITS-1, 15)
            stride = pow(2, K-lag-1, 15)
            assert sum(all(symbol(q, pow(2, HEIGHT, 15)-(start+i*stride)**2) == 1
                           for q in (3, 5)) for i in range(15)) == 2
    print("Witness miss fraction with complete periods", float(fraction))
    return fraction


def ladder(n, q, c, d, replay):
    multiplier = (n+1)//2 if q == 3 else denominator(q)
    x = (2+pow(multiplier, -1, n)) % n
    left, right = x, (x*x-2) % n
    if replay:
        right = -right % n
    for bit in bin(c)[3:]:
        side = left if bit == "0" else right
        if replay:
            even = (2-side*side) % n
            odd = (multiplier*(right+left)**2+2) % n
        else:
            even = (side*side-2) % n
            odd = (multiplier*(right-left)**2+2) % n
        left, right = (even, odd) if bit == "0" else (odd, even)
    if replay:
        left = -left % n
    for _ in range(d-2):
        left = (2-left*left if replay else left*left-2) % n
    return left


def short_proofs(widths):
    stats = Counter()
    seen = set()
    for width, lag, u, v in product(widths, (2, 3), (0, 1, 3), (0, 1)):
        d = 2*width+10
        k = width+d
        y = ((1 << (k-d//2+1))-105*u) << (d//2)
        origin = 1+((27+90*v) << (d-1))
        stride = 1 << (k-lag-1)
        top = isqrt(2*y*y)
        for i in range(-((top+origin)//stride), (top-origin)//stride+1):
            x = origin+stride*i
            n = 2*y*y-x*x
            c = (n+1) >> d
            modulus = 1 << d
            assert c % 2 and n == c*modulus-1 and n > MENU[-1]
            stats["positions"] += 1
            if min(c % modulus, -c % modulus) <= (c-1)//(modulus-1):
                stats["distance"] += 1
                continue
            prime = bool(fmpz(n).is_prime())
            if gcd(n, prod(MENU)) > 1:
                assert not prime
                stats["small divisor"] += 1
                continue
            q = next((p for p in MENU if symbol(p, n) == -1), None)
            if q is None:
                stats["uncovered"] += 1
                continue
            seen.add(q)
            a = ladder(n, q, c, d, False)
            b = ladder(n, q, c, d, True)
            assert (a+b) % n == 0 and (a == 0) == prime
            stats["ladder pairs"] += 1
            stats["primes"] += prime
            stats["negative"] += x < 0
            stats["new primes"] += prime and n % 5 in (1, 4)
    print("Widths, counts, witnesses", widths, dict(stats), sorted(seen))


def every_ladder():
    n = 1000003
    for q in MENU:
        x = 4 if q == 3 else 2+pow(denominator(q), -1, n)
        prev, curr = 2, x
        for i in range(1, 253):
            if i % 4 == 2:
                assert ladder(n, q, i//2, 3, False) == curr
                assert ladder(n, q, i//2, 3, True) == -curr % n
            prev, curr = curr, (x*curr-prev) % n


def pilot():
    for lag in (19, 20, 21):
        s = 1 << (lag+1)
        j = isqrt(8*s*s)
        assert (F(j, s)+F(1, 1 << 60))**2+F(1, 1 << 22) < 2*(2-F(1, 1 << 75))**2
        assert (F(j+1, s)-F(1, 1 << 60))**2 > 8
        assert ceil(F(2*j+1, 1 << (lag-4))) == 182
    moment = wheel_moment(tuple(range(182)), 4, 17, 503)
    scale = max(F(r-33, comb(r, 17)) for r in range(34, 183))
    assert scale == max(F(r-33, comb(r, 17)) for r in range(34, 220))
    print("Wheel and scale", float(moment), float(scale))
    return moment*scale


def schedule(wheel, missing, seven, bits, delta):
    lags = (21, 21, 21, 20, 19, 19) if seven else (21, 21, 21, 21, 21, 20, 20, 19, 19)
    questions = 25 if seven else 28
    value = F(0)
    slots = 0
    for i in reversed(range(len(lags))):
        lag = lags[i]
        full = i < (2 if seven else 6)
        assert min(i+1, len(lags)-1)+lag+1+full <= questions
        n = 2*isqrt(1 << (2*lag+5))+1
        slots += n
        f = F(1) if full else F(40, 49)
        first = F(95*36999*n, 100*10000*HEIGHT)/F(693147181, 10**9)
        upper = F(37003, 10000*99999999)/F(2302585092, 10**9)
        second = F(105, 100)*upper**2*(n*n+3*n/F(665848, 10**7)**2)*(1+F(3, 10**12))
        assert 4*value <= 3*f and first > second
        loss = wheel*(1 << (lag-4))*F(2998, 1000*bits)**17
        loss *= F(1002*bits, 540*2048*delta)*F(10023, 10000)
        if not full:
            loss *= F(22, 21)
        value += (f-value)*(first-second)-max(value, f-value)*n*RATES[seven]-loss-F(1, 1 << 490)
    small_miss = missing*(slots+15*len(lags))*F(1154, 1000)/F(159817727206008, 10**7)
    small_miss += F(1, 1 << 200)
    assert small_miss < F(44, 10**6)
    value -= F(2, 1000)+F(1, 1 << 256)
    assert value-small_miss > F(1, 2)
    print("Bits, seven, slots, miss, short floor, long floor", bits, seven, slots,
          float(small_miss), float(value-small_miss), float(value-F(1, 1 << 34)))


def prices(bits):
    p = HEIGHT-D_BITS-1
    z = D_BITS-2
    active = ceil(2**(bits-7)+(2**(bits-1)+4.144*2**(bits/2))/((bits-5)*log(2)))
    sieve = (active*52e-6+1e-8*2**(bits-1)+5e-8*(2*active+182*2.77)+1)/86400
    for name, squares, linear in (("rational", 4*p+2*z+2, 16*p+2*z+128),
                                  ("long", 6*p+2*z+2, 9*p+2*z+128)):
        proof = [(squares*.0066899224+linear*rate)*HEIGHT/332192847/86400
                 for rate in (.001, 0.)]
        days = [(365-75-1/24-sieve-cost) for cost in proof]
        print("Proof, sieve, 28, 25", name, proof, sieve, [d/28 for d in days], [d/25 for d in days])


if __name__ == "__main__":
    missing = witnesses()
    every_ladder()
    short_proofs((7, 8))
    short_proofs((9, 10))
    wheel = pilot()
    for bits, delta in ((36, 13400), (38, 1024), (39, 1024), (40, 1024)):
        for seven in (False, True):
            schedule(wheel, missing, seven, bits, delta)
        prices(bits)
