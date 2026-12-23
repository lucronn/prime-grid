"""Independent whole-cell CRT, prefix geometry and a TF45 supply certificate."""

from fractions import Fraction as F
from math import factorial, isqrt, prod


K = 166_096_402
WIDTH = 4096
D = K - WIDTH
HOP = 9 << (WIDTH - 6)
COUNT = 1 << 2040
TARGET = range(4)


def primes():
    flags = bytearray([1]) * (2**16 + 1)
    for i in range(2, isqrt(len(flags)) + 1):
        if flags[i]:
            flags[i*i::i] = bytes((len(flags)-1-i*i)//i+1)
    return [i for i in range(2, len(flags)) if flags[i]]


def congruences(small):
    # In units of 2^(D-1), N is proportional to C-(b+u+t*HOP)^2.
    candidates = iter(p for p in small if p > 81 and p % 24 in (17, 23))
    forced = {}
    for t in range(-40, 41):
        if t in TARGET:
            continue
        for p in candidates:
            m = p*p
            scale = pow(2, D-1, m)
            u = pow(scale, -1, m)
            c = pow(2, 2*WIDTH+5, m)
            valid = [r for r in range(p) if (c-r*r) % p == 0 and
                     all((c-(r+(i-t)*HOP)**2) % p for i in TARGET)]
            if valid:
                break
        else:
            raise AssertionError('Small prime list exhausted')
        # Select the smaller allowable physical root. Exhaust its lifts.
        root = min(valid, key=lambda r: r*scale % p)
        digits = {(scale*scale*(c-v*v)) % m: v for v in range(root, m, p)}
        assert len(digits) == p and 0 in digits and p in digits
        assert (digits[0]-digits[p]) % p == 0
        forced[t] = p, (digits[p]-u-t*HOP) % m
    assert len(forced) == len({p for p, _ in forced.values()}) == 77
    return forced


def verify(small):
    forced = congruences(small)
    system = {p*p: r for p, r in forced.values()}
    system[18] = 9
    period = prod(system)
    origin = sum(r*(period//m)*pow(period//m, -1, m)
                 for m, r in system.items()) % period
    assert 0 < origin < period and period*COUNT < 1 << (WIDTH-7)
    assert all(origin % m == r for m, r in system.items())
    for t, (p, _) in forced.items():
        m = p*p
        center = pow(2, 2*K+3, m)
        unit = pow(2, D-1, m)
        for i in (*TARGET, t):
            x = (1 + unit*(origin+i*HOP)) % m
            value = (center-x*x) % m
            if i == t:
                assert value == p and 7*pow(p, -1, 24) % 3 == 2
            else:
                assert value % p
    # The center is 8 in units of 2^(2K), with offset increment 9/128.
    assert (40*9+1)**2 < 8*128**2 < (41*9-1)**2
    assert D >= 2*WIDTH + 7 and (K*2 + 3) == 332_192_807
    for b in (origin, origin + period*(COUNT-1)):
        assert b > 0 and b + 1 < 1 << (WIDTH-6)
        for t in TARGET:
            prefix = b+t*HOP
            assert 0 < prefix < 1 << WIDTH and prefix % 18 == 9
            assert (1+prefix*pow(2, D-1, 36)) % 36 == 1
            a = (1 << (2*WIDTH+5)) - prefix*prefix
            assert a > 0 and a % 4 == 3
        for i in range(-40, 41):
            for j in TARGET:
                if i == j:
                    continue
                # v2(x_i+x_j)=1, as both signed positions are 1 mod 4.
                delta = abs((i-j)*HOP)
                valuation = D-1 + (delta & -delta).bit_length()
                for depth in range(3):
                    assert (valuation >= K-6+depth) == ((i-j) % (1 << depth) == 0)
    good = [u for u in range(7) if all(
        (pow(2, 2*K+3, 7)-(1+(origin+period*u+t*HOP)*pow(2, D-1, 7))**2) % 7
        for t in TARGET)]
    assert len(good) == 1
    normalized = (1+(origin+period*good[0])*pow(2, D-1, 7))*pow(2, -K, 7) % 7
    factors = [p for p, _ in forced.values()]
    print('offsets, forced, primes, stride bits, free bits', 81, len(forced),
          (min(factors), max(factors)), period.bit_length(), WIDTH-7-period.bit_length())
    print('first b mod 10^12, u and normalized residue mod 7',
          origin % 10**12, good[0], normalized)


def sieve_bound(small):
    # Retain only the Rosser-Schoenfeld bounds V(2^45)>.0175, pi(2^45)<2^41.
    # Compute the upper bounds for the prefix with upward fixed-point rounding.
    scale = 1 << 40
    upper, mass, excess = scale, 0, 0
    for p in small:
        upper -= upper//p
        if p > 7 and p % 8 in (1, 7):
            mass += (8*scale+p-1)//p
            den = p*(p-8)
            excess += (32*scale+den-1)//den
    assert F(upper, scale) < F(507, 10000)
    assert F(mass, scale) < F(53, 10)
    assert F(excess, scale) + F(32, 65536-9) < 1
    # The remaining mass is <=8 log(V(65536)/V(2^45)) even using all primes.
    log_cap = F(107, 100)
    assert F(507, 175) < sum(log_cap**j/factorial(j) for j in range(10))
    assert F(53, 10) + 8*log_cap < 14
    # One good residue modulo seven. Use inclusion-exclusion of order 49.
    error = sum(F(1 << (44*j), factorial(j)) for j in range(50))
    assert error < 1 << 1950
    rate = (F(4, 11)**15 - F(14**50, factorial(50)))/7
    survivors = COUNT*rate - error
    assert survivors > 1 << 2014
    print('mass, excess, V upper, density floor, supply exponent',
          mass/scale, excess/scale, upper/scale, float(rate), int(survivors).bit_length()-1)
    # Separate replay of the order-41 estimate at the published mass ceiling.
    m = 4*(F(277, 100) - F(2, 7))
    assert m + sum(F(4, j) for j in range(9, 17)) < 13
    old_rate = F(4, 11)**13/7 - m**42/factorial(42)
    old_error = 7*sum(1 << (48*j) for j in range(42))
    assert old_error < 1 << 1972
    assert COUNT*old_rate - (1 << 1972) > 1 << 2000
    print('order-41 density and supply exponent', float(old_rate),
          int(COUNT*old_rate - (1 << 1972)).bit_length()-1)


if __name__ == '__main__':
    prefix_primes = primes()
    verify(prefix_primes)
    sieve_bound(prefix_primes)
