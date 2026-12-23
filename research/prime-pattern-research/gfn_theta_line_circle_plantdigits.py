"""Fragmented digit selections, odd Fourier phases and a finite line sieve."""

from bisect import bisect_right
from cmath import exp
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import comb, cos, factorial, gcd, isqrt, lcm, pi, prod, sin

from gfn_aligned_supply import prime_flags
from gfn_theta_line_circle_discriminants import character, primes_through
from gfn_theta_line_circle_plantlines import norm
from gfn_theta_line_lift_price import DAY, TARIFF, YEAR
from gfn_theta_line_linear import BITS


def cosine_upper(t):
    x = t*F(314159, 100000)
    return 1-x*x/2+x**4/24


def certificates():
    blocks = 5_600_000//1404
    gap = F(771, 1000)
    assert cosine_upper(F(11, 50)) < gap
    assert cosine_upper(F(1, 5))*cosine_upper(F(3, 25)) < gap
    assert gap**100 < F(1, 2**37)
    assert F(17321, 10000)**2 > 3
    walsh_square = 4*(2+F(17321, 10000))/27
    assert walsh_square**20 < F(1, 2**17)
    assert 37*blocks > 1454*100 and 17*blocks > (1454+240)*40
    assert 2*700 == 1400 and 7*196 <= 1400 and 9*150 <= 1400
    assert 1+700*F(69315, 100000) < 2**9
    assert 2*700+2*9-1454 == -36
    assert 7*82-1454 < -100 and 216-1454 < -100
    assert 2**80+2**24 < 2**81 and 240-360+82 < -36
    assert 82-98 == -16
    print("Windows, gap bits, Walsh bits net", blocks, 37*blocks//100, 17*blocks//40-240)
    miss = F(167, 100)**8/factorial(8)+F(1, 2**16)+F(1, 2**100)
    extra = F(25, 88)
    assert (1-F(82, 10000))*extra-miss/F(3, 5) > F(982, 1000)*extra
    assert F(2, 5)**10/factorial(10)+F(1, 2**51)+F(1, 2**100) < F(6, 10**10)
    assert (D(88)/25).ln()+D(".0082")+D(".4") < D("1.67")
    base = F(".0224")*F(".808")*F(".99998")*F("701.5")
    proof = 2*TARIFF*(2*BITS-112_000_000)
    for survival, attempts in ((F(".999999999"), 9), (F(".982")*extra, 3)):
        ceiling = (1/base+F(5, 3*2**36))/survival
        assert (1-ceiling)**(attempts-1) > F(1, 2) > (1-ceiling)**attempts
        two = 1-(1-ceiling)**2
        price = (75*DAY+(attempts+1)*proof)/YEAR
        print("Single, two, necessary attempts, T4-years",
              round(float(ceiling), 12), round(float(two), 12), attempts, round(price, 6))


def parity_budgets():
    length = 5_600_000
    assert F(16, 27)**4 < F(1, 8)
    assert length//360 > 3900
    assert 4*1_400_000 == length
    assert 4*(3*1_400_000//16-1) >= 1_000_000+80
    assert 1_400_000-1_000_000+1 > 3*1_400_000//16
    assert 1+500_000*F(69315, 100000) < 2**19
    proof = 2*TARIFF*(2*BITS-112_000_000)
    for groups in range(3901):
        if groups:
            z = (3*(length-8*groups)-1280)//(6*groups+32)
            assert 3*(length-groups*(2*z+8)) >= 16*(2*z+80)
        else:
            z = 500_000
        assert 700 <= z <= 500_000
        if groups not in (0, 1, 4, 240, 1000, 3900):
            continue
        base = F(".0224")*F(".808")*F(".99998")*F(2*z+3, 2)
        for survival in (F(".999999999"), F(".982")*F(25, 88)):
            ceiling = (1/base+F(5, 3*2**36))/survival
            if groups == 0:
                assert ceiling < F(".0004")
            p = D(ceiling.numerator)/ceiling.denominator
            n = int(-D(2).ln()/(1-p).ln())+1
            assert (1-p)**n < D(".5") < (1-p)**(n-1)
            price = (75*DAY+(n+1)*proof)/YEAR
            print("Groups, sieve bits, single, necessary attempts, years",
                  groups or "four equal", z, round(p, 12), n, round(price, 6))


def parity_windows():
    checked = 0
    for bits in (5, 7):
        for modulus in range(3, 16, 2):
            roots = [exp(2j*pi*((1 << k) % modulus)/modulus) for k in range(bits)]
            direct = [exp(2j*pi*(j % modulus)/modulus) for j in range(1 << bits)]
            for cuts in range(1 << (bits-1)):
                ends = [k+1 for k in range(bits-1) if cuts >> k & 1]+[bits]
                masks = []
                factors = []
                start = 0
                for end in ends:
                    masks.append((1 << end)-(1 << start))
                    a = prod((1+r)/2 for r in roots[start:end])
                    b = prod((1-r)/2 for r in roots[start:end])
                    bound = modulus/2**(end-start+1)
                    assert abs(a) <= bound+1e-12
                    assert abs(b) <= 2**(-3*((end-start)//2)/8)+1e-12
                    factors.append((a+b, a-b))
                    start = end
                observed = [0j]*(1 << len(masks))
                for j, value in enumerate(direct):
                    index = sum(((j & m).bit_count() % 2) << k for k, m in enumerate(masks))
                    observed[index] += value
                for index, total in enumerate(observed):
                    expected = prod(pair[index >> k & 1] for k, pair in enumerate(factors))
                    assert abs(total/2**(bits-len(masks))-expected) < 1e-12
                    checked += 1
    # Fixing every singleton parity can select just 0.
    assert abs(observed[0]) == 1
    print("Complete parity class phase checks", checked)


def hamming():
    assert 166_096_418+2 < 2**28
    assert F(4, 3)*(2*2**14+1) < 2**16
    windows = 5_600_000//1404
    for groups, low in ((1, F(".35")), (10, F(".45"))):
        pair = 1-low*(1-low)
        assert pair**(windows-groups+1)*2**(16*groups+1454) < 1
    assert F(".65")**1000*2**(160+400) < 1
    checked = contractions = 0
    for bits in (6, 8, 11):
        for modulus in range(3, 12, 2):
            for a in range(1, modulus):
                roots = [exp(2j*pi*((a << k) % modulus)/modulus) for k in range(bits)]
                sums = [0j]*(bits+1)
                for j in range(1 << bits):
                    sums[j.bit_count()] += exp(2j*pi*((j*a) % modulus)/modulus)
                assert sums[0] == 1  # No phase cancellation after fixing all bits to zero.
                for count in range(1, bits):
                    rho = count/bits
                    mass = comb(bits, count)*rho**count*(1-rho)**(bits-count)
                    assert mass >= .75/(2*bits**.5+1)
                    extracted = 0j
                    for k in range(bits+1):
                        angle = exp(2j*pi*k/(bits+1))
                        terms = [1-rho+rho*angle*r for r in roots]
                        extracted += prod(terms)*angle**(-count)
                        for i in range(bits-1):
                            v = (a << i) % modulus
                            if 3*min(v, modulus-v) >= modulus:
                                assert abs(terms[i]*terms[i+1]) <= 1-rho*(1-rho)+1e-12
                                contractions += 1
                    expected = sums[count]/comb(bits, count)
                    assert abs(expected-extracted/(mass*(bits+1))) < 1e-12
                    checked += 1
    print("Count identities and separated phase pairs", checked, contractions)


def short_windows():
    bits = 9
    masks = [m for m in range(1 << bits) if not m & (m >> 1)]
    gap = walsh = 0
    maximum_gap = maximum_walsh = 0.0
    for modulus in range(3, 2**(bits-4), 2):
        for a in range(1, modulus):
            phases = [pi*((a << j) % modulus)/modulus for j in range(bits)]
            factors = [(abs(cos(x)), abs(sin(x))) for x in phases]
            for mask in masks:
                value = prod(t[0] for j, t in enumerate(factors) if not (mask >> j) & 1)
                maximum_gap = max(maximum_gap, value)
                gap += 1
            for signs in range(1 << bits):
                value = prod(t[(signs >> j) & 1] for j, t in enumerate(factors))
                maximum_walsh = max(maximum_walsh, value)
                walsh += 1
    assert maximum_gap < .771 and maximum_walsh < 2**(-17/40)
    assert cos(pi/15)**3 > .771  # Free bits 0, 4, 8 at denominator 15.
    evens = range(0, 1 << bits, 2)
    assert abs(sum((-1)**j for j in evens)/len(evens)) == 1
    print("Gap and Walsh products, maxima", gap, walsh, maximum_gap, maximum_walsh)


def transform(weights):
    table = list(weights)
    block = 1
    while block < len(table):
        for start in range(0, len(table), 2*block):
            for i in range(start, start+block):
                a, b = table[i], table[i+block]
                table[i], table[i+block] = a+b, a-b
        block *= 2
    assert table[0] == sum(weights)
    return [(j, F(v, table[0])) for j, v in enumerate(table) if v]


def phases(weights, bits):
    spectrum = transform(weights)
    for modulus in (7, 17):
        for a in range(1, modulus):
            roots = [exp(2j*pi*((a << k) % modulus)/modulus) for k in range(bits)]
            direct = sum(w*exp(2j*pi*((a*j) % modulus)/modulus)
                         for j, w in enumerate(weights))/sum(weights)
            value = sum(float(c)*prod((1+(-1)**((mask >> k) & 1)*r)/2
                                      for k, r in enumerate(roots)) for mask, c in spectrum)
            assert abs(value-direct) < 1e-12
    return sum(abs(c) for _, c in spectrum)


def square(values, cutoff, count, labels, scores):
    factors = {p: len({j for j in range(p) if values[j] % p == 0})
               for p in primes_through(cutoff) if character(p) == 1}
    factors = {p: roots for p, roots in factors.items() if roots}
    assert all(r in (1, 2) for r in factors.values())
    densities = {}
    weights = {}
    for d in range(1, cutoff+1):
        ps = [p for p in factors if d % p == 0]
        if prod(ps) == d:
            densities[d] = (-1)**len(ps)*F(prod(factors[p] for p in ps), d)
            weights[d] = prod(F(factors[p], p-factors[p]) for p in ps)
    denominator = sum(weights.values())
    lam = {d: sum(w for e, w in weights.items() if e % d == 0)/(denominator*g)
           for d, g in densities.items()}
    assert lam[1] == 1 and max(abs(t) for t in lam.values()) == 1
    model = F(0)
    expansion = {}
    for d, x in lam.items():
        for e, y in lam.items():
            q = lcm(d, e)
            expansion[q] = expansion.get(q, 0)+x*y
            model += x*y*prod(F(r, p) for p, r in factors.items() if q % p == 0)
    assert model == 1/denominator
    exact = sum(w*sum(c for d, c in lam.items() if n % d == 0)**2
                for n, w in zip(values, scores))/count
    expanded = sum(c*sum(w for n, w in zip(values, scores) if n % q == 0)
                   for q, c in expansion.items())/count
    assert exact == expanded and exact >= F(sum(w for w, prime in zip(scores, labels) if prime), count)
    return len(expansion)


def panel(step, x, y, bits, target):
    size = 1 << bits
    values = [norm(x+step*j, y) for j in range(size)]
    assert min(values) > 119 and all(n % step == target for n in values)
    primes = [p for p, flag in enumerate(prime_flags(isqrt(values[-1]))) if flag]
    labels = [all(n % p for p in primes[:bisect_right(primes, isqrt(n))]) for n in values]
    mask = sum(1 << i for i in range(0, bits, 2))
    parity = [int(j.bit_count() % 2 == 0)*(1+2*((j & mask).bit_count() % 2)) for j in range(size)]
    laws = {"uniform": [1]*size, "alternating": [int(j & mask == 0) for j in range(size)],
            "parity": parity, "count": [int(j.bit_count() == bits//2) for j in range(size)]}
    keep = [gcd(x+step*j, y) == 1 and all(n % p for p in (7, 13, 17, 23, 29))
            for j, n in enumerate(values)]
    assert any(not passed for passed in keep) and all(ok or not label for ok, label in zip(keep, labels))
    assert any(gcd(x+step*j, y) > 1 for j in range(size))
    for name, scores in laws.items():
        count = sum(scores)
        mass = sum(s for s, ok in zip(scores, keep) if ok)
        prime = sum(w for w, label in zip(scores, labels) if label)
        amplitude = phases(scores, bits)
        checks = square(values, 119, count, labels, scores)
        assert mass > 0
        print("Step, bits, law, Walsh norm, input, kept, prime, moduli",
              step, bits, name, amplitude, count, mass, prime, checks)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        certificates()
        parity_budgets()
    short_windows()
    parity_windows()
    hamming()
    panel(48, 48_031, 14, 8, 41)
    panel(480, 76_853, 22, 9, 401)
