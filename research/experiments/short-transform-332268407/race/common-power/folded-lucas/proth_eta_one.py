"""Independent controls for a single randomized signed-binomial test per label."""

from fractions import Fraction
from math import comb, gcd, prod

from proth_eta_band34 import LIVE
from proth_eta_wide import AVAILABLE, LAST, prime_prefix


EXTRA = 20_000
CUTOFF = 240
DIGITS = 80
WIDTH = LAST+EXTRA


def sizes():
    assert 2*LAST > 332_192_835 and WIDTH < 332_192_807
    assert DIGITS*CUTOFF < EXTRA
    small = Fraction((1 << 34)+1, 2 << 34)**DIGITS
    small += Fraction(2, 1 << (EXTRA-DIGITS*CUTOFF))
    # Partition K=floor(k/p) into disjoint windows. Bound every partial window too.
    h = 1 << 80
    inv_length = Fraction(1, 1 << EXTRA)
    inv_prime = Fraction(1, 1 << CUTOFF)
    large = inv_prime+(1+inv_length)/h+inv_length
    large += (inv_prime+inv_length)*((h-1)*(h-2)//2)
    assert max(small, large) < Fraction(1, 1 << 79)
    risk = Fraction(LIVE, 1 << 79)
    assert risk < Fraction(1, 1 << 56)
    print("Small, large and total ceilings", float(small), float(large), float(risk))
    print("Total shared random bytes", (WIDTH+EXTRA+7)//8)
    for count in (LIVE, 3_840_000):
        chance = prime_prefix(count)-risk
        assert chance > Fraction(1, 2)
        print("Count, modeled floor, seconds per call, ns per index bit",
              count, float(chance), AVAILABLE/count, 1e9*AVAILABLE/count/WIDTH)


def digitwise(upper, lower, p):
    value = 1
    while lower:
        u, v = upper % p, lower % p
        if v > u:
            return 0
        value = value*comb(u, v) % p
        upper //= p
        lower //= p
    return value


def digits():
    checked = 0
    for p, d in ((3, 4), (5, 3), (7, 2), (11, 2)):
        m = p**d
        good = sum(digitwise(x, y, p) != 0 for x in range(m) for y in range(m))
        assert good == (p*(p+1)//2)**d
        checked += m*m
    print("Exhausted upper and lower digit words", checked)


def toy():
    direct = bad_pairs = trials = prime_trials = 0
    for n in range(5, 92, 2):
        primes = [p for p in range(3, n+1, 2)
                  if n % p == 0 and all(p % d for d in range(2, p))]
        if len(primes) == 1 and primes[0] != n:
            continue
        for t in range(1, 10):
            upper = t*n-1
            for k in range(n):
                c = comb(upper, k)
                passes = (-1)**k*c % n == 1
                trials += 1
                if primes == [n]:
                    assert passes
                    prime_trials += 1
                for p in primes:
                    assert c % p == digitwise(upper, k, p)
                    direct += 1
            for p in primes:
                if t % p == 0 or p == n:
                    continue
                power = p
                while n % (power*p) == 0:
                    power *= p
                m = t*n//p
                length = n//p
                passed = [(-1)**j*comb(m-1, j) % power == 1 for j in range(length)]
                for h in range(1, min(p, length)):
                    positions = [j for j in range(length-h) if passed[j] and passed[j+h]]
                    assert len(positions) <= (h-1)*((length+p-1)//p)
                    for j in positions:
                        a = prod(j+i-m for i in range(1, h+1))
                        b = prod(j+i for i in range(1, h+1))
                        assert (a-b) % (p*m) == 0
                        bad_pairs += 1
    print("Binomials, prime passes, Lucas matches, joint local passes",
          trials, prime_trials, direct, bad_pairs)


def shifted_digit_control():
    # Include prime powers, cofactor units, and every low-word carry across their boundary.
    total = 0
    for p in (3, 5, 7):
        for e in (1, 2):
            q = p**e
            for u in (2, p+1, p*p+2):
                n = q*u
                assert gcd(u, p) == 1
                for t in range(1, 9):
                    for k in range(min(n, 2*q+3)):
                        lhs = comb(t*n-1, k) % p
                        assert lhs == (-1)**(k%q)*comb(t*u-1, k//q) % p
                        total += 1
    print("Digit boundary checks", total)


if __name__ == "__main__":
    sizes()
    digits()
    toy()
    shifted_digit_control()
