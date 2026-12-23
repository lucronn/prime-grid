"""Local tests for the third-power fixed label and a dyadic alternative."""
from math import gcd, isqrt
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from grid_parallel_sqfamily import INDEX, POWER, fixed_label
from grid_strip_holdout import small_primes


M = 110_730_951


def shared_divisors():
    a,b = fmpz(1),fmpz(0)
    count = 0
    for k in range(1,4096):
        a,b = a-2*b,a+b
        if k % 2:
            old = a*a+4*b*b
            assert old.gcd(fixed_label(POWER,old)) == 1
            count += 1
    assert fixed_label(POWER,INDEX) == 29 and fixed_label(POWER,9) == 2
    # Large-prime necessary order from a short simultaneous relation.
    unit = 3+arb(2).sqrt()*2
    gap = (arb(POWER)/2)*arb(3).log()-(arb(31)*POWER/100+arb(1)/2)*unit.log()
    assert gap > arb(4).log()
    print("Previous coprime labels, prime order strict lower bound",count,31*POWER**2//100)


def algebraic_checks():
    z = fmpz_poly([0,1])
    a,b = fmpz_poly([1]),fmpz_poly([])
    count = 0
    for e in range(1,32):
        a,b = a-2*z*b,b+z*a
        if e % 2:
            poly = a*a+4*b*b
            content,factors = poly.factor()
            assert content == 1 and factors == [(poly,1)]
            count += 1
    c = z*z-z-2
    assert (c**3+12*c-16) % (z**3-3*z-6) == 0
    assert 4*3**3+27*2**2 == 216
    print("Irreducible seed polynomials",count)


def splitting_check():
    bound = 10_000
    forms = []
    for a in range(1,isqrt(216//3)+1):
        for b in range(-a+1,a+1):
            c,r = divmod(b*b+216,4*a)
            if not r and c >= a and gcd(a,b,c) == 1:
                forms.append((a,b,c))
    assert forms == [(1,0,54),(2,0,27),(5,-2,11),(5,2,11),(7,-6,9),(7,6,9)]
    primes = set(small_primes(bound))
    first = {x*x+216*y*y for y in range(isqrt(bound//216)+1)
             for x in range(isqrt(bound)+1)} & primes
    second = {2*x*x+27*y*y for y in range(1,isqrt(bound//27)+1,2)
              for x in range(1,isqrt(bound//2)+1,2)} & primes
    split = {p for p in primes if p % 4 == 1 and
             sum((z**3+3*z-2)%p == 0 for z in range(p)) == 3}
    assert first | second == split and not first & second
    assert {p % 24 for p in first} == {1}
    assert {p % 24 for p in second} == {5}
    observed = set()
    for p in sorted(primes):
        a,b = 1,0
        for index in range(1,513):
            a,b = (a-2*b)%p,(a+b)%p
            if index%6 == 3 and (a*a+4*b*b)%p == 0:
                observed.add(p)
                break
    assert observed <= split
    print("Local forms, split primes, seen on odd multiples of 3 through 512",
          len(first),len(second),len(split),len(observed))


def witness_size(m, extra):
    s = (14*m+28*extra+37)//17
    c = m-s
    assert c > 16*extra and s <= 6*c+2
    assert 3*s >= 21+14*c+28*extra
    return s


def cube(r):
    return 1+r*(12+r*(2*r-3))


def reduced():
    count = primes = verified_splits = 0
    for h in (1,5,7,11,13,17,19,23):
        extra = (h-1).bit_length()
        exponents = range(65,172,2) if h == 1 else range(100*extra+25,100*extra+41,2)
        for m in exponents:
            s = witness_size(m,extra)
            r = (1<<m)*h*h
            n = cube(r)
            assert n % 24 == 17 and n == (1-3*r)**2+2*r*(3-r)**2
            assert (n-1)&-(n-1) == 1<<(m+2)
            prime = bool(fmpz(n).is_prime())
            y = pow(3,(n-1)>>s,n)
            target = pow(y,1<<(s-1),n)
            assert (target == n-1) == prime
            assert gcd(target+1,n) == (n if prime else 1)
            count += 1
            primes += prime
    # Factor these smaller controls completely and check every proper divisor.
    for m in range(7,32,2):
        n = cube(1<<m)
        s = (14*m+37)//17
        divisors = [1]
        for p,a in fmpz(n).factor():
            divisors = [d*int(p)**j for d in divisors for j in range(a+1)]
        assert all(d%(1<<s) != 1 for d in divisors if 1 < d < n)
        verified_splits += len(divisors)-2
    print("Complete tests, primes, proper divisors",count,primes,verified_splits)


def full_size():
    primes = tuple(small_primes(4_000_000))
    assert len(primes) == 283_146
    rejected = []
    for m in range(110_730_937,M+1,2):
        factor = next((p for p in primes if cube(pow(2,m,p)) % p == 0),None)
        if m == M:
            assert factor is None
        else:
            assert factor
            rejected.append(factor)
    # Independent check in the unsimplified two-square representation.
    modulus = fmpz.primorial_ui(4_000_000)
    v = pow(fmpz(2),(M-1)//2,modulus)
    v2 = v*v % modulus
    a = 1-6*v2
    b = v*(3-2*v2) % modulus
    assert (a*a+4*b*b).gcd(modulus) == 1
    assert (a*a+4*b*b-cube(2*v2))%modulus == 0
    print("Earlier m factors",rejected)
    for bits in (0,27):
        s = witness_size(M,bits)
        # For R>=5 one has R³<N<2R³.
        lower = (3*M)*arb(2).log()/arb(10).log()
        upper = (3*(M+2*bits)+1)*arb(2).log()/arb(10).log()
        assert lower > 100_000_000
        print("Multiplier bits, verifier squares, log10 interval",bits,s-1,
              float(lower),float(upper))
    size = (2**27+4)//6+2**27//6
    assert size == 44_739_243


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.prec = 128
    ctx.threads = 1
    start = process_time()
    shared_divisors()
    algebraic_checks()
    splitting_check()
    reduced()
    full_size()
    print("CPU seconds",round(process_time()-start,4))
