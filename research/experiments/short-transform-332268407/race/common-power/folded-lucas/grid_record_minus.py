"""Check the ordinary sigma test, the sum over odd squares and its resolution."""
from math import gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_record_character import divisors
from grid_record_midpoints import FIRST, RECORD, S


def trace(u, power, n):
    """V_power(u) with V_0=2, V_1=u and V_(j+1)=u V_j - V_(j-1)."""
    x, y = 2, u
    for bit in bin(power)[2:]:
        odd = (x*y-u) % n
        if bit == "0":
            x, y = (x*x-2) % n, odd
        else:
            x, y = odd, (y*y-2) % n
    return x


def controls():
    values = []
    multiplicities = certified = 0
    for p in (2_097_211, 4_194_319, 8_388_617, 16_777_259):
        assert fmpz(p).is_prime()
        for b in range(2, isqrt(p)//4+1, 2):
            if isqrt(b)**2 == b:
                continue
            n = b*p*p - 1
            factors = [(int(q), e) for q, e in fmpz(n).factor()]
            ds = divisors(factors)
            assert all(d % p not in (1, p-1) for d in ds if 1 < d < n)
            sigma = sum(ds)
            assert sigma == fmpz(n).divisor_sigma(1)
            prime = bool(fmpz(n).is_prime())
            assert (sigma % p == 0) == prime
            multiplicities += any(e > 1 for _, e in factors)
            values.append(fmpz(n))
            if prime:
                assert sigma == b*p*p
                for u in range(3, 100):
                    if fmpz(u*u-4).jacobi(n) != -1:
                        continue
                    t = trace(u, b*p, n)
                    if gcd(t-2, n) == 1:
                        assert trace(t, p, n) == 2
                        certified += 1
                        break
                else:
                    raise ArithmeticError("No trace witness in control range")
    print("labels, repeated factors, primes with independent certificates",
          len(values), multiplicities, certified)
    for name, function in (("sigma", lambda n: n.divisor_sigma(1)), ("is_prime", fmpz.is_prime)):
        times = []
        for _ in range(5):
            start = process_time()
            for n in values:
                function(n)
            times.append(process_time()-start)
        print(name, "median CPU seconds", round(median(times), 6))

    # Drop each of the two restrictions in turn.
    p = 2_097_397
    assert fmpz(p).is_prime() and fmpz(2*p-1).is_prime()
    for b in (4, 4*p+2):
        n = fmpz(b*p*p-1)
        assert not n.is_prime() and n.divisor_sigma(1) % p == 0
        print("outside hypotheses", p, b, n.factor())


def direct(b, p=1):
    m = b*p*p
    return sum(int(fmpz(m-x*x).divisor_sigma(1))
               for x in range(1, isqrt(m-1)+1, 2) if p == 1 or x % p)


def aggregate():
    checked = 0
    for p in (7, 11, 13, 17, 19, 23, 29, 31, 37, 43, 47, 71, 127):
        for b in range(4, p, 4):
            chi = int(fmpz(b).jacobi(p))
            assert direct(b, p) == p*(p*p-p-1-chi)*direct(b)
            checked += 1
    print("aggregate checks", checked)
    p, b = 8_388_617, 72
    ns = [b*p*p-x*x for x in (1, 2*p-1, 2*p+1)]
    residues = [int(fmpz(n).divisor_sigma(1) % p) for n in ns]
    assert residues == [0, 5_410_515, 5_600_694]
    assert fmpz(ns[0]).is_prime()
    print("same square residue, different summands", ns, residues)
    # All full-size labels are odd. At least this many positive odd squares
    # other than one have residue one modulo the record prime.
    assert S % 2 and FIRST > 2**22
    assert ((S-1)//2 + 22) == 29_816_586
    assert S + 58 + 3 < RECORD//2


def precision(p, b):
    """Indistinguishable inputs at h digits and a selector at h+1 digits."""
    m = p*p*b
    xs = range(1, isqrt(m-1)+1, 2)
    zs = [x*x for x in xs if x*x % p == 1]
    h = len(zs)-1
    assert h == len(xs)//p + (len(xs)-1)//p
    modulus = p**h
    nodes = [(z-1)//p for z in zs]
    assert len({y % p for y in nodes}) == h+1
    weights = [pow(prod(y-v for v in nodes if v != y), -1, modulus) for y in nodes]
    assert gcd(weights[0], p) == 1
    for power in range(h+5):
        assert sum(w*pow(z, power, modulus) for z, w in zip(zs, weights)) % modulus == 0
    # An exact selector discards every other square. Only h factors cost a digit.
    higher = modulus*p
    x1 = 1
    for x in xs[1:]:
        x1 = x1*(1-x*x) % higher
    assert x1 % modulus == 0 and x1
    return h


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    controls()
    aggregate()
    tests = [precision(p, b) for p in (11, 17, 31, 47, 71, 127) for b in range(8, p, 4)]
    print("sharp precision checks, max h", len(tests), max(tests))
