"""Test the missing-prime band of the Gaussian heat sum and its numerical bounds."""

from itertools import product
from math import cos, exp, fsum, isqrt, log, pi, prod, sqrt
from time import process_time

from flint import arb, ctx, fmpz
from proth_cm58squareheat import weight


def band(u, s):
    n = 1+58*(s << u)**2
    assert fmpz(n).is_prime()
    d = 3*n
    T = sqrt(d)
    upper = isqrt(4*d)
    prime = bytearray([1])*(upper+1)
    for p in range(2, isqrt(upper)+1):
        if prime[p]:
            prime[p*p::p] = bytes(1+(upper-p*p)//p)
    signs = [int(fmpz(m).jacobi(d)) for m in range(1, 6)]
    coeffs = [fsum(sign*weight(m*q/T) for m, sign in enumerate(signs, 1))
              for q in range(isqrt(d)+1, upper+1) if prime[q]]
    assert min(coeffs) > 0 and all(a > b for a, b in zip(coeffs, coeffs[1:]))
    for k in (1, 4):
        scale = pi*k/2
        logmag = fsum(log(abs(cos(scale*a))) for a in coeffs)
        print("u, s, primes, harmonic, magnitude", u, s, len(coeffs), k, exp(logmag))
        if u == 5:
            first = coeffs[:12]
            exact = fsum(cos(scale*fsum(e*a for e, a in zip(eps, first)))
                         for eps in product((-1, 1), repeat=len(first))) / 2**12
            assert abs(exact-prod(cos(scale*a) for a in first)) < 1e-14


def constants():
    with ctx.workprec(128):
        q = (-3*arb.pi()).exp()
        ratio = (1-q)**(-2)-1
        assert ratio < arb("0.000162")
        assert 4*(-4*arb.pi()).exp()*(1-ratio) > arb("0.00001")
        assert 24*100_000*(1 << 46) < 1 << 70
        assert (2*arb(2).log()/3) > arb("0.46")
        assert arb("0.3")/((166_096_436+1)*arb(2).log()) > arb(2)**(-30)
        assert arb(2)**(256+265+940)*arb(-1024).exp() < 1
        gap = arb(2)**(-130)
        assert 2*(gap+gap*gap)+1/(arb.pi()**2*gap*2**264)+arb(2)**(-940) < 4*gap


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    constants()
    for u, s in ((5, 1), (13, 1), (11, 37), (14, 19)):
        band(u, s)
    print("Internal CPU", process_time()-start)
