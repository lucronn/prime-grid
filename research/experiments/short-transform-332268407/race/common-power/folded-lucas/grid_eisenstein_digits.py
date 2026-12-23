"""Read up to seven prime locations from a short window of the ordinary gcd."""
from fractions import Fraction
from itertools import combinations
from math import comb, exp, gcd, isqrt, lcm, log1p, prod
from random import Random
from time import process_time

from flint import ctx, fmpz, fmpz_poly
from gmpy2 import mpz

from grid_eisenstein_monomial import B, YEAR, four, parameters
from grid_eisenstein_slice import prime_range
from grid_eisenstein_wheel import M, build


def dimensions(bound, capacity):
    limit = bound**(2*capacity)
    maximum = max(comb(capacity,j)*4**j for j in range(capacity+1))
    return limit, 2*maximum*limit**2


def recover(data, unit, radix, bound, capacity):
    """Successive rational reconstruction of the packed coefficients."""
    limit, required = dimensions(bound, capacity)
    if radix <= required or gcd(unit,radix) != 1:
        raise ValueError("Insufficient radix or noninvertible multiplier")
    modulus = radix**capacity
    if not 0 <= data < modulus:
        raise ValueError("Invalid window or multiplier")
    polynomial = [Fraction(1)]
    for j in range(1, capacity+1):
        data = data*pow(unit,-1,modulus) % modulus
        digit = data % radix
        # digit*d = n + h*radix. The nearest h/d gives n/d.
        nearest = Fraction(digit,radix).limit_denominator(limit-1)
        value = digit - radix*nearest
        den = value.denominator
        if gcd(den,radix) != 1 or not (0 <= value < comb(capacity,j)*4**j):
            raise ValueError("Coefficient out of range")
        polynomial.append(value)
        carry = (data - value.numerator*pow(den,-1,modulus)) % modulus
        if carry % radix:
            raise ValueError("Nonzero carry below current digit")
        data = carry//radix
        modulus //= radix

    scale = lcm(*(v.denominator for v in polynomial))
    exact = fmpz_poly([int(v*scale) for v in polynomial])
    content, factors = exact.factor()
    if content != 1:
        raise ValueError("Expected a primitive polynomial")
    positions = []
    for linear, exponent in factors:
        if linear.degree() != 1 or exponent != 1:
            raise ValueError("Expected distinct linear factors")
        d, square = int(linear[0]), int(linear[1])
        if not (0 < square < 4*d < 4*bound**2):
            raise ValueError("Invalid grid factor")
        a, b = isqrt(square), isqrt((4*d-square)//3)
        small = fmpz(d).factor()
        if (a*a != square or a*a+3*b*b != 4*d or a % 2 != 1 or b % 2 != 1
                or len(small) != 2 or any(p > bound or p % 3 != 1 or e != 1 for p,e in small)):
            raise ValueError("Invalid grid coordinate")
        positions.append((a,b,d))
    return sorted(positions)


def channels(low, high, bound, capacity):
    primes = [q for q in prime_range(low,high) if q % 3 == 1]
    radix = prod(primes)
    assert min(primes) > 2*bound and radix > dimensions(bound,capacity)[1]
    return primes


def pieces(primes, capacity):
    """CRT weights for (G−1)/Q from G modulo the separate q^(capacity+1)."""
    radix = prod(primes)
    for q in primes:
        base = q**capacity
        partial = radix**capacity//base
        weight = partial*pow(partial*(radix//q),-1,base)
        yield q,base*q,weight


def combine(outputs, primes, capacity):
    data = 0
    for q,modulus,weight in pieces(primes,capacity):
        residue = outputs[q]
        if not 0 <= residue < modulus or residue % q != 1:
            raise ValueError("Invalid marker residue")
        data += (residue//q)*weight
    return data % (prod(primes)**capacity)


def planted(split, primes, unit, local):
    """Known full-size positions only. Compare local and joint projections."""
    capacity = 7
    radix = prod(primes)
    packed = radix**(capacity+1)
    rng = Random(30030)
    pool = [int(p) for p in split]
    shared = four(pool[-2],pool[-1])+four(pool[-3],pool[-1])[:3]
    cases = [shared[:j] for j in range(capacity+1)]
    for size in range(1,capacity+1):
        for _ in range(64):
            chosen = set()
            while len(chosen) < size:
                r,s = sorted(rng.sample(pool,2))
                chosen.add(rng.choice(four(r,s)))
            cases.append(sorted(chosen))
    for positions in cases:
        outputs = {}
        for q,t in local.items():
            mod = q**(capacity+1)
            outputs[q] = prod(1+t*a*a*pow(d,-1,mod) for a,b,d in positions) % mod
        data = combine(outputs,primes,capacity)
        marker = prod(1+radix*unit*a*a*pow(d,-1,packed) for a,b,d in positions) % packed
        assert marker == 1+radix*data
        assert recover(data,unit,radix,B,capacity) == sorted(positions)
    print("Full-coordinate planted cases",len(cases))


def controls():
    bound,capacity = 19,3
    split = [7,13,19]
    primes = []
    for q in prime_range(2*bound+1,500):
        if q % 3 == 1:
            primes.append(q)
        if prod(primes) >= 2**68:
            break
    radix = prod(primes)
    positions = [p for r,s in combinations(split,2) for p in four(r,s)]
    base = lcm(*(i for i in range(1,2*bound+1) if gcd(i,6)==1))
    k = base**2*radix
    counts = [0]*(capacity+1)
    print("Reduced projection primes",primes)
    for m in range(204,248):
        u = 3**m
        z = k*u
        assert u > 64*k*k
        t = z*(z+1)
        labels = [1+t*a*a//d for a,b,d in positions]
        known = [n for n in labels if fmpz(n).is_prime()]
        expected = sorted(pos for pos,n in zip(positions,labels) if n in known)
        large = prod(mpz(n) for n in labels)
        power = pow(mpz(2),base*base*t//3,large)
        marker = gcd(large,power*power+power+1)
        assert marker == prod(known)
        outputs = {q: marker % q**(capacity+1) for q in primes}
        data = combine(outputs,primes,capacity)
        assert data == (marker//radix) % radix**capacity
        assert recover(data,t//radix,radix,bound,capacity) == expected
        counts[len(known)] += 1
        if len(known) >= 2:
            print("Multiple prime controls",m,expected)
    print("Reduced gcd batches by hit count",counts)
    assert all(counts)


def pocklington(n,z,primes):
    """Independently certify the 3,177-bit control with the known part of n−1."""
    known = z*17**2//91
    assert known*(z+1) == n-1 and known**2 > n
    for base in (2,3):
        assert pow(mpz(base),n-1,n) == 1
    for q in [3,5,7,11,13,17,19,23]+primes:
        assert fmpz(q).is_prime() and known % q == 0
        witness = 3 if q == 5 else 2
        assert gcd(pow(mpz(witness),(n-1)//q,n)-1,n) == 1
        while known % q == 0:
            known //= q
    assert known == 1


def collision(primes):
    """Two reduced multipliers agree on all 27 raw channels but differ after the gcd."""
    radix = prod(primes)
    packed = radix**8
    base = 185_910_725
    k = base**2*radix*119
    period = lcm(*(q-1 for q in primes))
    stride = radix**7*period
    while stride % 3 == 0:
        stride //= 3
    multiplier = pow(3,670-6000,stride)
    if multiplier % 3 == 0:
        multiplier += stride
    assert gcd(multiplier,6*radix) == 1
    cases = []
    for m,factor,expected in ((670,k,[(17,5,91)]),(6000,k*multiplier,[])):
        u = mpz(3)**m
        assert u > 64*factor*factor
        z = factor*u
        t = z*(z+1)
        n = 1+t*17*17//91
        if expected:
            pocklington(n,z,primes)
        else:
            assert n % 181 == 0
        exponent = base*base*t//3
        value = pow(mpz(2),exponent,n)
        marker = gcd(n,value*value+value+1)
        assert marker == (n if expected else 1)
        assert (pow(value,3,n) == 1) == bool(expected)
        unit = int(t % packed)//radix
        assert recover((marker % packed)//radix,unit,radix,B,7) == expected
        raw = (z % packed,n % packed,exponent % (period*radix**7),
               pow(mpz(2),exponent,mpz(packed)))
        cases.append(raw)
        print("Collision exponent, candidate bits, prime flag",m,n.bit_length(),bool(expected))
    assert cases[0] == cases[1]


def full_grid():
    capacity = 7
    split,a = parameters()
    factor,_,survival = build()
    k = a*a*factor
    primes = channels(147949,148549,B,capacity)
    radix = prod(primes)
    assert len(primes) == 27 and k % radix == 0
    assert (radix**capacity).bit_length() == 3247
    packed = radix**(capacity+1)
    z = int(k % packed)*pow(3,M,packed) % packed
    unit = (z*(z+1) % packed)//radix
    assert gcd(unit,radix) == 1
    print("Radix, bits of window and raw modulus",radix,(radix**capacity).bit_length(),packed.bit_length())
    local = {}
    for q in primes:
        modulus = q**(capacity+1)
        small = int(k % modulus)*pow(3,M,modulus) % modulus
        local[q] = small*(small+1) % modulus
        assert local[q] == radix*unit % modulus
    planted(split,primes,unit,local)
    collision(primes)
    comparison(4*comb(len(split),2),survival)


def comparison(count, survival):
    p = 1/(100000010.62707*2.302585092994046*survival)
    def odds(n):
        return sum(comb(n,j)*p**j*exp((n-j)*log1p(-p)) for j in range(1,8))
    lo,hi = 0,5_000_000
    while lo+1 < hi:
        mid = (lo+hi)//2
        if odds(mid) >= 0.5:
            hi = mid
        else:
            lo = mid
    assert hi == 4_941_833
    bits = hi*332_192_806-1_028_988_264_776
    print("Illustrative p, crossing, adjacent odds, all",p,hi,odds(lo),odds(hi),odds(count))
    print("Dense TB and write years",bits/8e12,bits*332_192_804/(8*320e9*YEAR))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    ctx.threads = 1
    start = process_time()
    controls()
    full_grid()
    print("CPU seconds",process_time()-start)
