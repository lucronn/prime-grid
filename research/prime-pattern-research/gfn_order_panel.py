"""Local odds after observing all odd multiples at levels other than the target."""

from collections import defaultdict
from math import exp, gcd, lcm, log, prod

import gmpy2 as mp
import numpy as np

from gfn_sibling_density import HEIGHT, L, LIVE, PLAN
from structure import primes_through, progression_primes


ORDERS = sorted({round(2**(i/4)) for i in range(4, 161)})


def controls():
    fields = inputs = perfect = partial = 0
    counterexample = None
    for j in range(1, 7):
        length = 1 << j
        for q in primes_through(257):
            if (q-1) % (2*length):
                continue
            k = (q-1)//(2*length)
            r = k//(k & -k)
            d = (k & -k).bit_length()-1
            early = unresolved = roots = 0
            for b in range(q):
                # Every odd m is represented modulo 2r for each relevant level's
                # +/- equality, since the odd part of the order divides r.
                previous = any(pow(b, m << i, q) in (1, q-1)
                               for i in range(j) for m in range(1, 2*r, 2))
                later = any(pow(b, m << i, q) == q-1
                            for i in range(j+1, j+1+d) for m in range(1, 2*r, 2))
                sector = b != 0 and not (previous or later)
                symbol = pow(b, length*r, q)
                assert previous == (symbol == 1) and sector == (symbol == q-1)
                assert not (previous and later)
                root = pow(b, length, q) == q-1
                assert root == (sector and pow(b, 2*length, q) == 1)
                if d == 0:
                    assert symbol == pow(b, (q-1)//2, q)
                elif later and counterexample is None:
                    counterexample = (j, q, b, k, r, symbol)
                early += previous
                unresolved += sector
                roots += root
                inputs += 1
            assert early == unresolved == length*r and roots == length
            fields += 1
            perfect += r == 1
            partial += r > 1 and d > 0
    assert perfect and partial and counterexample
    print("Fields, inputs, direct equivalences, mixed k, example", fields, inputs,
          perfect, partial, counterexample)


def local_terms(primes, full):
    for q in primes:
        k = (q-1)//(2*L)
        r = k//(k & -k)
        safe = q-L*r if full else L*r
        yield q, safe


def orders(terms, h, full):
    """Locate the smallest bound on a fixed grid. Only final choices receive credit."""
    w = 1/(2*(1 << h)-1)
    variance = w*(h/2+np.pi**2/4) if full else w*w+w/2
    if terms:
        q, safe = np.asarray(terms, dtype=np.float64).T
        left = np.log(safe/q)
        right = np.log1p(-safe/q)
        positive = -np.log1p(-L/q)
        with np.errstate(divide="ignore"):
            negative = np.log1p(-L/(q-safe))+positive
    estimates = []
    for t in ORDERS:
        if (t-2)*w > 30:
            break
        price = t*(t-1)/2*exp((t-2)*w)*variance
        if terms:
            price += np.logaddexp(left+t*positive, right+t*negative).sum()
        estimates.append((t, price))
    return {m:min(estimates, key=lambda row: (log(LIVE/m)+row[1])/row[0])[0]
            for m in (12, PLAN)}


def upper(terms, h, full, m, t):
    one = mp.mpfr(1)
    w = one/(2*(1 << h)-1)
    variance = w*(one*h/2+mp.const_pi()**2/4) if full else w*w+w/2
    tail = (one*t*(t-1)/2)*mp.exp((t-2)*w)*variance
    prefix = mp.mpfr(0)
    for q, safe in terms:
        unresolved = q-safe
        positive = (one*q/(q-L))**t
        negative = (one*q*(unresolved-L)/(unresolved*(q-L)))**t
        moment = (safe*positive+unresolved*negative)/q
        assert moment >= 1
        prefix += mp.log(moment)
    excess = mp.expm1((mp.log(one*LIVE/m)+prefix+tail)/t)
    print("m, t, prefix, tail, excess", m, t, float(prefix), float(tail), excess)
    return excess


def compare():
    primes = [q for q in progression_primes(2*L, 1 << 40) if q > 1 << 32]
    assert len(primes) == 9704
    for full in (False, True):
        for depth in (32, 40, 61, 70):
            h = max(40, depth)-23
            terms = list(local_terms(primes, full)) if depth == 32 else []
            print("Full, screen", full, depth)
            selected = orders(terms, h, full)
            with mp.context(precision=112, round=mp.RoundUp):
                for m, t in selected.items():
                    excess = upper(terms, h, full, m, t)
                    if depth == 32 and m == 12:
                        rate = mp.mpfr("1.781072417990198")*32/HEIGHT
                        print("Gross posterior union cap", (1+excess)*m*rate)
    print("First-band direct lift", prod(q/(q-L) for q in primes))


def richer_panels():
    # Inside the target sector, all higher positive tests pass precisely
    # when the odd part of the order divides every proposed multiplier.
    checked = 0
    for j, q in ((2, 17), (2, 41), (3, 97), (3, 193), (3, 241)):
        length = 1 << j
        k = (q-1)//(2*length)
        r = k//(k & -k)
        sector = [b for b in range(q) if pow(b, length*r, q) == q-1]
        for mults in ((), (3,), (5,), (3, 5), (r,), (1,)):
            g = gcd(r, *mults)
            accepted = [b for b in sector if all(pow(b, 2*length*m, q) == 1 for m in mults)]
            assert len(accepted) == length*g
            assert sum(pow(b, length, q) == q-1 for b in accepted) == length
            checked += 1
    print("Gcd controls", checked)


def characters():
    cells = runs = 0
    for j in range(1, 7):
        length = 1 << j
        for q in primes_through(257):
            if (q-1) % (2*length):
                continue
            k = (q-1)//(2*length)
            r = k//(k & -k)
            sector = [b for b in range(q) if pow(b, length*r, q) == q-1]
            for limit in (18, 22, q-1):
                orders = [n for n in range(1, limit+1) if (q-1) % n == 0]
                kernel = (q-1)//lcm(*orders)
                for multiplier in (r, 3, 5, 1):
                    unresolved = defaultdict(list)
                    for b in sector:
                        if pow(b, 2*length*multiplier, q) != 1:
                            continue
                        key = tuple(pow(b, (q-1)//n, q) for n in orders)
                        unresolved[key].append(pow(b, length, q) == q-1)
                    h = gcd(r, multiplier, kernel)
                    assert sum(map(sum, unresolved.values())) == length
                    for flags in unresolved.values():
                        assert sum(flags)*h in (0, len(flags))
                        cells += 1
                    runs += 1
    print("Joint character laws, cells", runs, cells)
    for limit in (18, 22, 23):
        value = lcm(*range(1, limit+1))
        print("Cutoff, maximum odd index", limit, value//(value & -value))


def refine():
    scale = 1 << 64
    total = count = 0
    for q in progression_primes(2*L, 1 << 44):
        if q <= 1 << 40:
            continue
        k = (q-1)//(2*L)
        r = k//(k & -k)
        total += -(-scale//((2*k-1)*r))
        count += 1
    with mp.context(precision=112, round=mp.RoundUp):
        one = mp.mpfr(1)
        w = one/(2**18-1)
        band = one*total/scale
        rest = (one*21/2+mp.const_pi()**2/4)/(2**22-1)
        t = 512
        price = (one*t*(t-1)/2)*mp.exp((t-2)*w)*(band+rest)
        extra = mp.expm1((mp.log(one*LIVE/PLAN)+price)/t)
        print("40-bit band count, scaled sum, variance, tail, excess", count, total, band, rest, extra)
    for m in (12, PLAN):
        t = round(2*log(LIVE/m)/log(1.005))
        with mp.context(precision=112, round=mp.RoundDown):
            one = mp.mpfr(1)
            available = t*mp.log(one*201/200)+mp.log(one*m/LIVE)
        with mp.context(precision=112, round=mp.RoundUp):
            w = one/(2**48-1)
            variance = w*(one*47/2+mp.const_pi()**2/4)
            unit = (one*t*(t-1)/2)*mp.exp((t-2)*w)*variance
        with mp.context(precision=112, round=mp.RoundDown):
            threshold = available/unit
            print("70-bit quota, order, lower bound on necessary C", m, t, threshold)


if __name__ == "__main__":
    controls()
    compare()
    richer_panels()
    refine()
    characters()
