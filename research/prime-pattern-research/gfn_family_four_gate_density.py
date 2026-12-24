"""Variance of adaptive fourth-power rankings with the progression filter."""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb, isqrt, prod

from gfn_family_four_adaptive_rank import (
    D, PAIR, POOL, QUOTAS, T, UPPER, exp_upper, root_upper,
)


START = 129*T//100
CAP = F(9, 10**7)
MINIMUM = F(1, 10**9)
X = 50
PRIMES = tuple(p for p in range(3, 158, 2) if all(p % d for d in range(2, isqrt(p)+1)))


def mass(start, primes):
    density = prod((F(p-1, p) for p in primes), start=F(1))
    return density/(start-1)+F(2**len(primes)-1, start**2)


def interval_checks():
    # No primality assumption: the sieve leaves a superset.
    assert len(PRIMES) == 36 and START**8 < 8*T**8
    checked = 0
    for count in (0, 1, 2, 4, 8):
        primes = PRIMES[:count]
        density = prod((F(p-1, p) for p in primes), start=F(1))
        for start in (2, 17, 101, 512):
            actual = complete = F(0)
            seen = 0
            for length in range(1, 513):
                t = start+length-1
                keep = all((1+2**24*t) % p for p in primes)
                seen += keep
                complete += F(1, t*t)
                actual += F(int(keep), t*t)
                assert abs(seen-density*length) <= 2**count-1
                assert abs(actual-density*complete) <= F(2**count-1, start*start)
                assert actual <= mass(start, primes)
                checked += 1
    print("Exact interval controls", checked)


def variation(start, rho2):
    step = F(D, start)
    v = D*rho2/(1-step)**2
    b = step/(1-step)
    deviation = root_upper(2*X*v)+F(2*X, 3)*b
    assert deviation**2 >= 2*X*(v+b*deviation/3)
    epsilon = deviation+D*rho2/(2*(1-step))
    term = total = F(1)
    for j in range(1, 121):
        term *= F(X, j)
        total += term
    beta = 2*POOL/total
    assert beta < F(2, 10**15) and CAP*exp_upper(epsilon) < UPPER
    variance = exp_upper(D*rho2/(1-F(1, start))**2)-1
    return epsilon, beta, variance


def dependence(start, rho2, strength):
    rho = F(strength, start)
    joint = UPPER**2*exp_upper(PAIR*strength**2*rho2/(1-rho)**2)/(1-rho)**2
    return comb(POOL, 2)*joint*(PAIR+strength)*rho2


def budget(start, rho2, quota):
    eps, beta, variance = variation(start, rho2)
    charged = dependence(start, rho2, D)+dependence(start, rho2, 1)
    k = quota-1
    assert k < POOL//2 and quota*CAP/(1-CAP) < F(3, 2)
    linear = exp_upper(2*eps)/(1-CAP)*root_upper(k*(POOL-k)*variance)
    curve = POOL*CAP**2*variance/(2*(1-UPPER)**2)
    tail = beta*(1+POOL*CAP/((1-CAP)*MINIMUM))
    units = linear+curve/MINIMUM+tail+8*(charged+beta)/MINIMUM
    if (start, rho2) == (START, mass(START, PRIMES)):
        assert units < F(9, 10)
        assert units < 1-8*F(1, 10**11)/MINIMUM
        print("Full sieve, eps ppm, variance, dependence, linear, remainder, deficit",
              *(float(x) for x in (eps*10**6, variance, charged, linear, units-linear,
                                   MINIMUM*(1-units)/8)))
    return units


def controls():
    """Exhaust posterior subset choices and the good/bad event split for four rows."""
    m = 4
    tested = fixed = ties = switching = 0
    for values in combinations_with_replacement((0, 3, 6, 7, 12), m):
        theta = [F(x, 32) for x in reversed(values)]
        for k in (1, 2):
            tau = theta[k]
            if tau == 0:
                continue
            high = {i for i, x in enumerate(theta) if x > F(9, 7)*tau}
            centers = [1 if i in high else F(k, m) for i in range(m)]
            public_miss = prod(1-x for x in theta[:k+1])
            choices = tuple(combinations(range(m), k))
            good = 0
            bias = total = F(0)
            for shift in (1, 4):
                for signs in product((-1, 1), repeat=m):
                    change = [F(shift*s, 8) for s in signs]
                    rates = [x*(1+y) for x, y in zip(theta, change, strict=True)]
                    miss = {c: prod(1-rates[i] for i in c) for c in choices}
                    best = min(miss.values())
                    linear = [x*y/(1-x) for x, y in zip(theta, change, strict=True)]
                    base = sum(c*z for c, z in zip(centers, linear, strict=True))
                    total += base
                    if shift != 1:
                        continue
                    good += 1
                    bias += base
                    ties += sum(v == best for v in miss.values()) > 1
                    for choice in choices:
                        if miss[choice] != best:
                            continue
                        assert high.issubset(choice)
                        fixed += bool(high)
                        switching += choice != tuple(range(k))
                        masked = [F(int(i in choice))-centers[i] for i in range(m)]
                        norm = sum(x*x for x in masked)
                        assert norm == F(k*(m-k), m)-len(high)*F(m-k, m)**2
                        diff = sum(z*x for z, x in zip(linear, masked, strict=True))
                        variance = sum(change[i]**2 for i in range(m))
                        assert diff**2 <= norm*(F(9, 7)*tau/(1-max(theta)))**2*variance
                        curve = sum((theta[i]*change[i])**2 for i in range(m))*2
                        assert public_miss-best <= public_miss*(-tau+base+diff+curve)
                        tested += 1
            assert total == 0 and bias <= (32-good)*m*max(theta)/(1-max(theta))
    assert min(fixed, ties, switching) > 0
    print("Optimizers tested, with fixed rows, tied replies, changed lists",
          tested, fixed, ties, switching)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    interval_checks()
    controls()
    for size in QUOTAS:
        print("Quota", size)
        for count in (-1, 0, 4, 8, 16, 36):
            start = T if count < 0 else START
            rho2 = mass(start, PRIMES[:max(0, count)])
            bound = budget(start, rho2, size)
            print("Odd prime count, scaled mass, maximum gain in units of cutoff",
                  count, float(T*rho2), float(bound))
