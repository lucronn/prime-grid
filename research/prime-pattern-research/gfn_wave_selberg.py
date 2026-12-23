"""Sign-weighted upper sieve for progression primes in the GFN query bound."""

from fractions import Fraction as F
from functools import cache
from itertools import accumulate, product
from math import gcd, lcm

from flint import arb, fmpz
from gmpy2 import jacobi


LAST_D = 56_032_534_376
SHIFT = 21


def finite_weights():
    """Exact diagonalization and absolute norm of the odd Selberg weights."""
    panels = 0
    for z in (5, 15, 32, 100):
        mu = {d: int(fmpz(d).moebius_mu()) for d in range(1, z+1, 2)}
        support = [d for d in mu if mu[d]]
        phi = {d: int(fmpz(d).euler_phi()) for d in support}
        total = sum(F(1, phi[d]) for d in support)
        weights = {}
        for e in support:
            partial = sum(F(1, phi[d]) for d in support if d*e <= z and gcd(d, e) == 1)
            weights[e] = F(mu[e]*e, phi[e])*partial/total
        assert weights[1] == 1
        assert sum(weights[d]*weights[e]/lcm(d, e) for d, e in product(support, repeat=2)) == 1/total
        assert total*sum(map(abs, weights.values())) == sum(
            F(sum(e for e in support if m % e == 0), phi[m]) for m in support)
        assert total >= sum(F(1, n) for n in range(1, z+1, 2))
        for shift, kernel in product((8, 32), (1, 3, 5, 15, 35)):
            observed = 0
            majorant = F(0)
            for k in range(1, 301):
                q = 1+shift*k
                sign = int(jacobi(q, kernel))*(-1)**k
                observed += int(q > kernel and sign == 1 and fmpz(q).is_prime())
                majorant += F(1+sign, 2)*sum(weight for e, weight in weights.items() if q % e == 0)**2
            assert observed <= majorant+z
            panels += 1

    kernels = 0
    for d in range(1, 102, 2):
        if not fmpz(d).moebius_mu():
            continue
        partial = list(accumulate(((-1)**j*int(jacobi(j, d)) for j in range(2*d)), initial=0))
        assert partial[-1] == 0
        # Every cyclic interval is a difference of prefix sums.
        bound = 2*arb(d).sqrt()*(2+arb(2*d).log())/arb.pi()
        assert max(partial)-min(partial) < bound
        kernels += 1
    print("Selberg supports, majorant panels, full cyclic intervals for kernels", 4, panels, kernels)


def certify_constants():
    error = arb(1)/2+arb(LAST_D).sqrt()*(2+arb(2*LAST_D).log())/arb.pi()
    assert error < 2**SHIFT
    limits = []
    for s, limit in ((arb(0), "1.70"), (arb(1)/2, "4.17")):
        tail = (2*arb(17)**(s-2)+arb(17)**(s-1)/(1-s))/(1-arb(1)/17)
        bound = tail.exp()
        for p in (3, 5, 7, 11, 13):
            bound *= 1+2*arb(p)**s/(p*(p-1))
        assert bound < arb(limit)
        limits.append(bound)
    least_z = arb(".4")*arb(10).exp()
    assert arb("1.70")+arb("4.17")/least_z.sqrt() < arb("1.75")
    assert 2*sum(arb(1)/n for n in range(1, 17, 2))-arb(17).log() > arb("1.2")
    assert 2*(arb(".4").log()+arb("1.2")) > arb(".567")
    assert least_z*(20+arb(".567"))**2/(2**SHIFT*arb(20).exp()) < arb(".001")
    assert (2*arb("1.75")*arb(".4"))**2+arb(".001") < 2*(arb(".567")+arb(".414"))
    print("Sign error and product bounds", error.str(15), *(v.str(13) for v in limits))


@cache
def early_integral(start, intervals):
    log2 = arb(2).log()
    bits = arb(start).log()/log2
    width = arb(12)/intervals
    total = arb(0)
    for j in range(1, intervals+1):
        fraction = 1-arb(2)**(-j*width)
        first = (bits+(j-1)*width-SHIFT)*log2+fraction.log()
        assert first > 20
        total += 2*fraction*(1+width*log2/(first-arb(".414"))).log()
    return total


def integral(start, intervals, split):
    offset = SHIFT+arb(".414")/arb(2).log()
    baseline = arb(start).log()/arb(2).log()+12
    assert split > baseline
    return early_integral(start, intervals)+2*((split-offset)/(baseline-offset)).log()
