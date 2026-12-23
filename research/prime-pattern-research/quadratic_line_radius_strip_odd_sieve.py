"""Full prime-power triangular sums and the price of clipping their support."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod

from flint import fmpz

from quadratic_line_radius_strip_anchored import labels, marker, norm_pairs, square, symbol
from quadratic_line_radius_strip_ternary_line import median, trial
from structure import primes_through


def complete(total):
    if total % 16 or not square(total//16):
        return 0
    return int(gcd(isqrt(total//16), 6) == 1)


def census():
    stats = Counter()
    witness = None
    for p in (13, 37, 61, 109):
        for v in range(1, isqrt((p-1)//3)+1, 2):
            base = p+3*v*v
            assert base < 2*p and norm_pairs(base, p) == 1
            for j in (1, 2):
                total = p**(2*j)*base
                blocks = [0]*(j+1)
                clipped = primes = 0
                for u, n in labels(total):
                    assert n % 24 == 13
                    power = 0
                    w = u
                    while w % p == 0:
                        w //= p
                        power += 1
                    assert power <= j
                    bit = marker(n)
                    blocks[power] ^= bit
                    stats["positions"] += 1
                    if power:
                        assert n % (p*p) == 0 and n > p*p
                        stats["composite slice"] += 1
                        continue
                    stats["retained"] += 1
                    if 2*n > total:
                        clipped ^= bit
                    if n <= 8192:
                        assert trial(n) == bool(fmpz(n).is_prime())
                        stats["trial checks"] += 1
                    if bit:
                        prime = int(fmpz(n).is_prime())
                        primes += prime
                        stats["false marks"] += 1-prime
                        if not prime and witness is None:
                            witness = (p, v, j, u, n)
                assert blocks[:-1] == [1]*j
                assert blocks[j] == (complete(base) ^ (j % 2))
                assert sum(blocks) % 2 == complete(total) == complete(base)
                stats["queries"] += 1
                stats["full odd"] += complete(total)
                stats["primitive primes"] += primes
                stats["changed at half"] += clipped != 1
                stats["changed on prime-only"] += primes % 2 != 1
    print("Complete and primitive", dict(stats), "sample false mark", witness)


def residues(q):
    if q == 7:
        return [0]
    return [v for v in range(1, q) if symbol(3+9*v*v, q) == -1]


def local():
    stats = Counter()
    for q in primes_through(251)[2:]:
        c = 2 if q == 7 else 1
        options = residues(q)
        if q != 7:
            assert len(options) >= (q-3)//2
        for v in options:
            total = 1+3*v*v
            assert symbol(3*total, q) == -1
            assert symbol(3*(total-c), q) == 1
            stats["choices"] += 1
        for lift in range(q):
            total = 1+3*options[0]**2+lift*q
            for root in range(q):
                if (3*root*root-total+c) % q:
                    continue
                digit = ((total-c-3*root*root)//q)*pow(6*root, -1, q) % q
                assert (3*(root+q*digit)**2-total+c) % (q*q) == 0
                stats["lifts"] += 1
        stats["primes"] += 1
    for bound in (5, 7, 11, 13):
        primes = primes_through(bound)[2:]
        wheel = prod(primes)
        v, modulus = 1, 24
        for q in primes:
            v += modulus*((residues(q)[0]-v)*pow(modulus, -1, q) % q)
            modulus *= q
        p = 1+9*wheel*((4*pow(9*wheel, -1, 16)) % 16)
        stride = 144*wheel
        p += max(0, (3*v*v-p)//stride+1)*stride
        while not fmpz(p).is_prime():
            p += stride
        total = p**4*(p+3*v*v)
        assert p % 16 == 5 and p % (9*wheel) == 1
        assert v < 24*wheel and v % 24 == 1
        assert total % 16 == 8 and total % 9 == 4 and 3*v*v < p
        assert total-3*(p*p*v)**2 == p**5
        hits = 0
        for u in range(1, 2*wheel+1, 2):
            n = total-3*u*u
            assert gcd(n, wheel) == 1
            hits += all(n % q == (2 if q == 7 else 1) for q in primes)
        assert hits == 2**len(primes)
        stats["period positions"] += wheel
        stats["joint roots"] += hits
    print("Local constraints", dict(stats))


def budget():
    # Exponents are bounds on logarithms, no production powers.
    assert 24_678_263+8+8+2*26-33_219_280 < -8_500_000
    assert 2*(24_678_263+5)+2-66_438_560 < -17_000_000
    assert 4*96**5 > 3*100**5 and 101*98**5 < 100**6
    assert 166_096_402-160_087_465-2+1_077_870 > 7_086_800
    assert 166_096_401-67 > 166_096_330
    low = 5*Fraction("1.0774")*(1-Fraction(1, 2**120))/2**23
    high = 5*Fraction("1.0820")*(1+Fraction(1, 10**7))/2**23
    assert median(high) == 1_074_776 and median(low) == 1_079_365
    print("Auxiliary tests for half odds", median(high), median(low))


if __name__ == "__main__":
    census()
    local()
    budget()
