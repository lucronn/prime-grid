"""Demand the actual prime residue at each ordinary theta coefficient."""

from fractions import Fraction
from math import prod
from time import process_time

from flint import arb, ctx, fmpz

from proth_cm58 import principal_depth
from proth_cm58depth import B, ball, charge, estimates
from proth_cm58forms import FORMS, cornacchia, evaluate, gate
from proth_cm58partial import split_repeats

N = 13_886_957
T = 1 << 26
PLANS = ((3, 3), (2, 3), (3, 5), (2, 5), (1, 11), (1, 13), (1, 19), (0, 29), (0, 2))


def strict(counts, depth, modulus):
    values = (counts[0], *counts[2:2+depth])
    return all(v % modulus == 1 for v in values)


def verify():
    totals = [0]*len(PLANS)
    primes = original = 0
    for i in range(11_071):
        S = (3073+6*i) << 9
        n = 1+58*S*S
        counts, factors, _ = evaluate(S)
        prime = len(factors) == 1 and factors[0][1] == 1
        assert prime == bool(fmpz(n).is_prime())
        primes += prime
        original += gate(counts)
        levels = min(principal_depth(p, S) for p, _ in factors)
        for j, (k, mod) in enumerate(PLANS):
            yes = strict(counts, k, mod)
            assert yes or not prime
            if all(e == 1 for _, e in factors):
                assert yes == (levels >= k and pow(2, len(factors)-1, mod) == 1)
            totals[j] += yes
        if i in (357, 6246):
            print("False pass", i, n, factors, counts)
    print("Inputs, primes, original gate and stricter passes", i+1, primes, original, totals)


def adversarial():
    """Layer-three primes at which to force a known congruence, then a prime cofactor."""
    u = 128
    forced = []
    s, step = 1, 6
    for a in range(4097, 4500, 2):
        p = a*a+3712
        if not fmpz(p).is_prime():
            continue
        forced.append(p)
        root = 8*pow(a << u, -1, p) % p
        s += step*((root-s)*pow(step, -1, p) % p)
        step *= p
        if len(forced) == 4:
            break
    s += 24*step
    S = s << u
    n = 1+58*S*S
    last, rem = divmod(n, prod(forced))
    assert not rem and fmpz(last).is_prime()
    factors = [(p, 1) for p in forced+[last]]
    assert len(set(factors)) == 5 and all(p > B for p, _ in factors)
    assert s % 6 == 1 and 29*s*s < 1 << (2*u+1)
    assert pow(3, (n-1)//2, n) != n-1
    counts = tuple(len(cornacchia(n, d, factors)) for d in FORMS)
    assert counts == (16,)*5 and strict(counts, 3, 5)
    print("Forced squarefree pass", s, forced, last, n.bit_length(), counts)


def restricted(nu, moment, mod):
    if mod == 2:
        return 0, arb(0)
    order = next(j for j in range(1, mod) if pow(2, j, mod) == 1)
    # For j >= 128, consecutive terms have ratio below 1/8.
    assert nu < 8
    power = arb(1)
    total = arb(0)
    for j in range(1, 129):
        term = power*(nu/j+moment*(j+1))
        if j == 128:
            total += term*8/7
        elif j % order == 0:
            total += term
        power *= nu/j
    return order, total


def floor(tries, ratio, repeats):
    beta = ball(charge(tries))
    values = []
    for mean in (arb(3)/2, arb(20)/11, arb(11)/5):
        second = 11*mean**2/10
        base = max((4*mean-second)/6, (6*mean-second)/12)
        values.append(base-beta*(mean*ratio+repeats))
    return min(values)


def plans():
    all_repeats = split_repeats(octaves=4, bin_bits=8)
    assert all_repeats < Fraction("0.251579")
    data = [estimates(k) for k in range(4)]
    for k, (low, _, _, count, nu, m, repeated) in enumerate(data):
        print("k, min L, primes, mass, moment and repeats", k, low.str(8), count,
              nu.str(11), m.str(11), repeated.str(9))
    for k, mod in PLANS:
        nu, m, repeated = data[k][-3:]
        order, ratio = restricted(nu, m, mod)
        if k == 0:
            repeated = arb("0.251579")
        elif mod == 3:
            repeated = 2*arb(T)/B**2
        else:
            repeated += 2*arb(T)*(1+arb(1)/B)/B**2
        tries = next(r for r in range(1, 13) if floor(r, ratio, repeated) > arb(1)/2)
        lower = floor(tries, ratio, repeated)
        seconds = (31_535_000-(tries+1)*2_300_000)/N
        print("Plan", k, mod, order, ratio.str(10), repeated.str(9),
              tries, (100*lower).str(10), round(seconds, 6))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    verify()
    simple = process_time()
    adversarial()
    challenge = process_time()
    plans()
    print("CPU controls, challenge, estimates and total",
          simple-start, challenge-simple, process_time()-challenge, process_time()-start)
