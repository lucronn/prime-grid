"""What survives a cutoff on the direct odd dilations in the weighted locator?"""
from math import gcd, prod

from flint import arb, ctx, fmpz

from grid_affine_depth import mertens
from grid_circle_certified import FACTORS, N
from grid_order_new_theta36_weighted import reduced_series, weight


def bounds():
    two = arb(2)
    y, z = two**25, two**32
    delta = arb("2.072")/y.sqrt()
    main = (z.log()/y.log()).log()
    harmonic = main+delta*(main+2/y.log())
    density = arb(prod(FACTORS))/prod(p-1 for p in FACTORS)
    rate = density*(1+two**-492)*(1+two**-115)/((N-32)*two.log())
    labels = 3*(2**24-1)
    shifted = labels*rate*harmonic
    powers = labels*z*(N+2)*two**((N+2)//2-221243920)
    assert powers < two**-55000000
    cell_bits = 221243920-2*2**25-74-1
    ratio = mertens(28)[1]*(1+two**-492)
    guess = 2*ratio/(cell_bits*two.log())
    total = shifted+powers+guess+two**-74
    print("Reciprocal sum, any correction, default guess and total upper",
          *(v.str(13) for v in (harmonic, shifted, guess, total)))
    assert ratio < 35 and total < arb("0.316")


def reduced():
    q, bits, length = 61, 9, 7
    step = 24*q
    start = ((1 << 15)+step-1)//step
    limit = 1+12*q+step*(2*start-1+(length-1)*(start//length))
    signal = reduced_series(limit, bits)
    mask = (1 << bits)-1
    eligible = corrections = primes = false = 0
    for a in range(start, 2*start):
        for b in range(1, start//length+1):
            raw = 0
            for i in range(length):
                n = 1+12*q+step*(a+b*i)
                value = weight(n, bits)
                raw += (i+1)*value
                if gcd(n, 2*3*5*7*11*13) != 1:
                    continue
                eligible += 1
                terms = [int(signal[(n//d)//2]) for d in range(3, 44, 2) if n % d == 0]
                assert len(terms) <= 1
                partial = (value-sum(terms)) & mask
                corrections += any(terms)
                prime = bool(fmpz(n).is_prime())
                assert not prime or partial == value
                primes += prime
                false += bool(partial) and not prime
            assert raw % 8 == 4
    print("Eligible positions, corrections, primes, composite nonzero values",
          eligible, corrections, primes, false)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    bounds()
    reduced()
