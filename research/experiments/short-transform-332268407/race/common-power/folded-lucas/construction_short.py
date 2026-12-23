"""Small controls for the fixed-point certificate and polynomial density bounds."""

from math import gcd, isqrt, log, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly


def fixed_point(y, s, n):
    first = y*y % n
    last = first
    for _ in range(s-1):
        last = last*last % n
    return last == y, first == y


def count_controls():
    cases = checked = primes = 0
    for s in (3, 5):
        p = 2**s-1
        for multiplier in range(1, p):
            n = 1 + p*(p+1)*multiplier
            if multiplier == 4:
                assert n == (2*p+1)**2
                continue
            prime = all(n % d for d in range(2, isqrt(n)+1))
            count = nontrivial = produced = 0
            for z in range(n):
                fixed, idem = fixed_point(z, s, n)
                count += fixed
                nontrivial += fixed and not idem
                y = pow(z, (p+1)*multiplier, n)
                if prime:
                    assert pow(y, p+1, n) == y
                    produced += y*y % n != y
            assert nontrivial == (p-1 if prime else 0)
            assert count == (p+1 if prime else 2**len(fmpz(n).factor()))
            if prime:
                assert produced == (p-1)*(p+1)*multiplier
            checked += n
            cases += 1
            primes += prime
    print("Exhaustive small inputs, primes, residues", cases, primes, checked)


def proth_controls():
    cases = primes = 0
    for s in (7, 13, 17, 19, 31):
        p = 2**s-1
        assert fmpz(p).is_prime()
        for shift in range(4, 11, 2):
            for v in range(5, 1 << shift, 6):
                if (v << shift) >= p:
                    break
                k = s+shift
                n = 1 + (v*p << k)
                assert v*p < 2**k and n % 24 == 17
                prime = bool(fmpz(n).is_prime())
                assert prime == (pow(3, (n-1)//2, n) == n-1)
                found = False
                for z in range(2, 12):
                    y = pow(z, v << k, n)
                    fixed, idem = fixed_point(y, s, n)
                    found |= fixed and not idem
                assert found == prime
                cases += 1
                primes += prime
    print("Proth comparisons, prime hits", cases, primes)


def construction_bounds():
    s, k = 136_279_841, 195_912_967
    last = 5+6*((2**28-6)//6)
    digits = arb(10).log()
    # P > (15/16) 2^s.
    lo = ((s+k)*arb(2).log() + (arb(75)/16).log())/digits
    hi = ((s+k)*arb(2).log() + arb(last+1).log())/digits
    assert 100_000_000 < lo < hi < 100_000_008
    assert k-s+28 < s-1 and s+28 < k
    assert s % 2 == k % 2 == 1 and last == 268_435_451
    print("Candidates, verifier steps, producer plus verifier minimum",
          1+(last-5)//6, s, s+k)


def mertens_error(bits):
    linear = bits * arb(2).log()
    return ((5*linear+8)/16+2) / (2**(bits//2))


def density_bounds():
    # All inequalities use balls, rounding outwards.
    size = 2**29
    discr = 3 * 2**57
    x = 2**128
    root = 2**64
    logx = 128*arb(2).log()
    assert 88 < logx < 90
    assert (2*size-1)*(size*arb(2).log()+arb(size).log()+arb(size+1).log()/2) < discr
    assert 1/(2*arb.pi()) + arb(2)/88 < arb(1)/5
    assert 1/(8*arb.pi()) + arb(2)/88**2 + arb(1)/88 < arb(1)/16
    assert 1/(8*arb.pi()) + arb(2)/23**2 < arb(1)/16
    assert 34*arb(2).log() > 23
    error = (arb(129)/32 * discr/5 + arb(size+1)/16 *
             (arb(129)/32*logx+arb(65)/16))/root
    error += arb(4)*size*discr/(x*logx)
    error += arb(1)/x + arb(2)*size*2**78/x
    assert error < arb("0.019")
    upper = logx * (arb.const_euler() + mertens_error(128) + arb("0.019")).exp()
    lower34 = 34*arb(2).log() * (arb.const_euler()-mertens_error(34)).exp()
    assert upper < arb("161.06") and upper/lower34 < arb("3.838")
    assert (arb(1)/1088).exp() < arb("1.00092")
    print("Log tail bound, total multiplier, ratio to 34-bit wheel", error, upper, upper/lower34)

    probability = arb("161.06")/(99_999_999 * arb(10).log())
    independent = -arb(2).log()/(1-probability).log()
    union = 1/(2*probability)
    assert 990_953 < independent < 990_954 and 714_822 < union < 714_823
    assert 31_536_000/independent < arb("31.824") and 31_536_000/union < arb("44.118")
    assert independent * 2_256_001 / 31_536_000 > 70_890
    print("Modeled probability ceiling, independent and union thresholds", probability, independent, union)


def calibration():
    # A finite local model on small polynomials only.
    primes = [p for p in range(2, 258) if all(p % i for i in range(2, isqrt(p)+1))]
    wheel = prod(p for p in primes if p <= 13)
    small_product = prod(p for p in primes if p <= 97)
    for m in (0, 5, 8, 9, 10):
        f = fmpz_poly.cyclotomic(m) if m else fmpz_poly([1+2**32, 3*2**31])
        roots = {}
        for p in primes:
            count = sum(int(f(x)) % p == 0 for x in range(p))
            if m:
                conductor = m
                while conductor % p == 0:
                    conductor //= p
                expected = sum(gcd(i, conductor) == 1 for i in range(1, conductor+1))
                assert count == (expected if (p-1) % conductor == 0 else 0)
            else:
                assert count == int(p > 3)
            roots[p] = count
        good = sum(gcd(int(f(x)), wheel) == 1 for x in range(wheel))
        assert good == prod(p-roots[p] for p in primes if p <= 13)
        density = prod((p-(roots[p] if p > 97 else 0))/(p-1) for p in primes)
        values = [int(f(x)) for x in range(4096, 8192)]
        survivors = [value for value in values if gcd(value, small_product) == 1]
        hits = sum(bool(fmpz(value).is_prime()) for value in survivors)
        assert hits == sum(bool(fmpz(value).is_prime()) for value in values)
        estimate = sum(density/log(value) for value in survivors)
        print("m, surviving, prime, finite model", m, len(survivors), hits, round(estimate, 2))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 144
    start = process_time()
    count_controls()
    proth_controls()
    construction_bounds()
    density_bounds()
    calibration()
    print("CPU seconds", process_time()-start)
