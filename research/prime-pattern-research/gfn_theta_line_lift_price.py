"""Supply and price checks for the shared lift on the 26-bit progression."""

from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction
from math import isqrt

from cf_sieve import prime_quotients
from gfn_theta_line_linear import BITS, EXECUTION, FLOOR, rate, schedule


PANEL = 5_420_000
K = 3*PANEL-2
LOG_H = 332_192_808
HALF = LOG_H//2
SHIFT = 85_000_000
Y = 2**26
DEPTH = 25
DAY = 86400
YEAR = 31557600
TARIFF = D(".0066899224")


def padding(ratio):
    """Pad a positive rational just above itself using primes from the wheel."""
    a = 0
    z = ratio
    while z >= 5 << 48:
        z /= 5
        a += 1
    assert 1 << 48 <= z < 5 << 48
    n = isqrt(int(z))+1
    n += (1-n) % 6
    gap = n*n-z
    u = isqrt((gap.numerator-1)//gap.denominator)
    u -= u % 6
    assert 0 < n-u <= n+u < Y and (n-u) % 6 == (n+u) % 6 == 1
    assert 0 < n*n-u*u-z < 2**18
    v = 5**a*(n-u)*(n+u)
    assert ratio < v < ratio*(1+Fraction(1, 2**30))
    return v


def supply():
    # Summing upper binary lengths uses only the quotient sieve, no large wheel.
    counts, _ = prime_quotients(24)
    assert counts[2**24] == 1077871
    upper24 = sum(b*(counts[2**b]-counts[2**(b-1)]) for b in range(2, 25))
    extra = 4096*24
    log_j_base = SHIFT+48_402_919+extra
    log_t_base = SHIFT+upper24+extra+96_987_712-48_402_918
    assert log_j_base < HALF-48
    starts = LOG_H-26-(HALF+1)-log_t_base-3-1
    assert starts > 7_000_000
    n_max = isqrt(5 << 48)+6
    u_max = isqrt(12*n_max+36)
    assert n_max+u_max < Y and 12*(u_max+1)+36 < 1 << 18
    assert K < 2**24 and K*(1+Fraction(1, Y)) < Y
    assert LOG_H+25 <= BITS < 4*SHIFT
    assert LOG_H*D(2).log10() > 99_999_999
    root_bits = 2*SHIFT-1-K.bit_length()
    rhs_bits = HALF+1+(2*K*(K+1)+2*K).bit_length()
    assert root_bits-rhs_bits > 3_000_000
    print("P24 upper, J0, T0, start bits, precision margin",
          upper24, log_j_base, log_t_base, starts, root_bits-rhs_bits)
    # Include exact squares, strict adjacent multiples, and both endpoints.
    trials = 0
    for i in range(0, 100, 3):
        n = 2**24+i
        for j in (-36, -1, 0, 1, 36):
            for factor in (1, 5, 5**15):
                if n*n+j >= 2**48:
                    padding(Fraction((n*n+j)*factor))
                    trials += 1
    for a in (1, 3, 5**12):
        padding(Fraction((5 << 48)*a-1, a))
        trials += 1
    print("Padding controls", trials)


def debit():
    return EXECUTION+D("1.2")**2/(Y-1)+D(2)**-128


def score(n, rho, cap=None):
    groups = schedule(n, DEPTH)
    energy = D(sum(g*g for g in groups))/n**2
    if cap is None:
        cap = energy+D(".005")
    t = n*rate(26, rho)
    assert t <= D("1.2") and energy <= cap and cap*D("1.2")**2 < 1
    return 1-(-t+cap*t*t/2).exp()-debit()


def prices():
    for rho in (D(1), D(".99")):
        p = rate(26, rho)
        chance = score(PANEL, rho, D(".15"))
        assert chance >= FLOOR
        low = (1-FLOOR-debit()).ln()/(1-p).ln()
        n = int(low.to_integral_value(rounding=ROUND_CEILING))
        assert n <= PANEL and 1-(1-p)**(n-1)-debit() < FLOOR <= 1-(1-p)**n-debit()
        print("Density, net floor, direct quota", rho, round(chance, 15), n)
        for s in (112_000_000, 2*SHIFT):
            proof = (2*BITS-s)*2*TARIFF
            direct = (75*DAY+(n+1)*proof)/YEAR
            print("Shift, proof seconds, full direct T4-years", s, proof, round(direct, 6))
    lo, hi = 5_000_000, PANEL
    while lo+1 < hi:
        mid = (lo+hi)//2
        if score(mid, D(".99")) >= FLOOR:
            hi = mid
        else:
            lo = mid
    left, right = [score(n, D(".99")) for n in (lo, hi)]
    assert left < FLOOR <= right
    print("Equal plus .005 at .99, last miss, first pass", hi, round(left, 15), round(right, 15))
    for mult in (1, 2, 3):
        proof = (2*BITS-2*SHIFT)*mult*TARIFF
        remaining = YEAR-75*DAY-2*proof
        print("Multiplier, remaining, fixed or marginal seconds", mult, remaining,
              round(remaining/DEPTH, 6), round(remaining/(PANEL-1), 9))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 54
        supply()
        prices()
