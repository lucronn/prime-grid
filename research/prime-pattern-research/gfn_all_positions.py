"""Modular counts of all later trial positions and finite recurrence checks."""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod

from flint import arb, ctx, fmpz, nmod_mat, nmod_poly

import gfn_single_tag as single
from structure import primes_through


E = single.HEIGHT//44


def envelope():
    primes = primes_through(8330)
    for y in (8311, 8317):
        index = primes.index(y)
        first = primes[index+1]
        modulus = prod(primes[:index+1])
        count = (E-1)//(first-1)
        mean_numerator = E-1+count
        lower, extra = divmod(mean_numerator, count)
        integer_ceiling = lower**(count-extra)*(lower+1)**extra
        assert (modulus > integer_ceiling) == (y == 8317)
        assert (modulus*count**count > mean_numerator**count) == (y == 8317)
        print("Endpoint, next, primes, slots, modulus bits, balanced product bits",
              y, first, index+1, count, modulus.bit_length(), integer_ceiling.bit_length())
    assert modulus.bit_length() == 11843 and count == 909
    return modulus


def price():
    # A uniform odd prime below 2**64. Subtract a slot for 2.
    population = Fraction(2**64-65, 64)-1
    risk = (E-1)*single.INVENTORY/population
    print("Whole-list false tag bound", float(risk))
    assert risk < Fraction(1, 10000)
    for density in (arb(1), arb(99)/100):
        p = single.nominal(single.HEIGHT, 44)*density
        exact = 1-(1-p)**single.INVENTORY-arb(str(single.LOSS))
        randomized = exact-arb(risk.numerator)/risk.denominator
        assert randomized > arb(".5")
        print("Density, deterministic and randomized net scores",
              density.str(4), exact.str(16), randomized.str(16))
    for _, _, bill in single.proof_prices():
        print("Seconds per input", round((31_557_600-bill)/single.INVENTORY, 9))


def panel(modulus):
    survivors = true = failed_bit = several = composite_positions = 0
    ordinary = full = 0
    example = None
    for b in range(98, 513, 2):
        n = b**4+1
        if n % 17 == 0:
            continue
        survivors += 1
        prime = bool(fmpz(n).is_prime())
        true += prime
        positions = range(33, b*b+1, 8)
        count = 0
        for d in positions:
            ordinary += count == 0
            if n % d == 0:
                count += 1
                composite_positions += not fmpz(d).is_prime()
        full += len(positions)
        half = sum(n % j == 0 for j in range(2, isqrt(n)+1))
        assert count == half and (count % modulus == 0) == prime
        several += count >= 2
        if count and count % 2 == 0:
            failed_bit += 1
            if example is None:
                example = b, n, count
    print("Survivors, primes, multiple hits, composite hits, false bit, example",
          survivors, true, several, composite_positions, failed_bit, example)
    print("Early and full position tests", ordinary, full)
    assert (survivors, true, several, composite_positions, failed_bit) == (158, 46, 27, 21, 0)
    assert ordinary < full


def repeated_position(modulus):
    for q in (41, 73, 89, 97):
        assert fmpz(q).is_prime()
        for root in range(1, q):
            if (root**4+1) % q:
                continue
            shift = -((root**4+1)//q)*pow(4*root**3, -1, q) % q
            b = root+shift*q
            while b <= 512 or b % 2:
                b += q*q
            for base in range(b, b+32*q*q, 2*q*q):
                n = base**4+1
                other, remainder = divmod(n, q*q)
                assert not remainder
                if other <= 32 or q == other or not fmpz(other).is_prime():
                    continue
                divisors = [q**i*other**j for i in range(3) for j in range(2)]
                hits = [a for a in divisors if 32 < a <= base**2]
                assert len(hits) == 2 and len(hits) % modulus != 0
                assert all(a % 8 == 1 and n % a == 0 for a in hits)
                print("Constructed false bit: base, small prime, cofactor, hits", base, q, other, hits)
                return
    raise AssertionError("missing repeated-position control")


def physical():
    positions = 4882+4693+9127+17728+35141
    wheel_bits = 44*positions+13*669+14+64
    assert wheel_bits+83_886_080 < 87_050_000
    assert positions+669+2 < 2**17-1
    k = 26_300_000
    low = 166_096_403-k-6*19
    assert low-4 == 139_796_285
    assert 4*87_050_000 < 3*low
    assert 87_050_000+2*(k+6*19+4)+2 < low-4
    assert k-26 > wheel_bits+1 and k+6*19+5 < 2**25
    # At least 1/2 of a 2^(k-26) interval survives alignment to wheel cycles.
    pole_bits = k-26-1-17+k-26
    assert pole_bits-1 > 52_599_900
    print("Progression sizes, W bits upper, L bits upper, exponent below degree",
          positions, wheel_bits, wheel_bits+83_886_080, pole_bits)


def prime_in_class(start, step, residue):
    p = start+(residue-start) % step
    while not fmpz(p).is_prime():
        p += step
    return p


def direct(n, cutoff, step, weight):
    total = 0
    for d in range(1, isqrt(n)+1):
        if n % d:
            continue
        q = n//d
        if 1 < d <= cutoff and d % step == 1:
            total += weight(d)
        if d != q and 1 < q <= cutoff and q % step == 1:
            total += weight(q)
    return total


def recurrence_check(step, stride, wheel, bound, field, colored):
    period = wheel*stride
    assert stride % step == 0 and wheel % field == 0
    terms = [d for d in range(1, bound+1, step) if gcd(d, wheel) == 1]
    first = prime_in_class(2*period*sum(terms)+2, period, 1)
    second = prime_in_class(4*first+1, period, 1)
    cutoff = first*bound
    short = cutoff//second
    assert short and 2*short < bound
    weight = (lambda a: 1+(a//step) % (field-1)) if colored else (lambda a: 1)
    z = nmod_poly([0, 1], field)
    top = nmod_poly([], field)
    bottom = nmod_poly([1], field)
    for b in terms:
        delta = weight(first*b)-int(b <= short)*weight(second*b)
        offset = -pow(period, -1, b) % b
        term = 1-z**b
        top = top*term+delta*z**offset*bottom
        bottom *= term
    degree = bottom.degree()-bottom.gcd(top).degree()
    assert degree >= sum(int(fmpz(b).euler_phi()) for b in terms if 2*b > bound)
    assert degree > 0
    samples = []
    for j in range(2*degree):
        n = 1+period*j
        assert n < first and n*second <= cutoff**2
        difference = direct(n*first, cutoff, step, weight)-direct(n*second, cutoff, step, weight)
        small = sum(weight(first*b)-int(b <= short)*weight(second*b)
                    for b in terms if n % b == 0)
        assert small == difference
        samples.append(difference % field)
    matrix = nmod_mat([samples[j:j+degree] for j in range(degree)], field)
    assert matrix.rank() == degree
    broken = prime_in_class(4*first+1, period, period-1)
    assert broken <= cutoff and broken % step != 1
    assert direct(broken, cutoff, step, weight) != weight(broken)
    return degree


def checks():
    cases = []
    for step, shift, field, colored in product((4, 8), (1, 2), (3, 5), (False, True)):
        for bound in (17, 25):
            cases.append(recurrence_check(step, step*shift, field, bound, field, colored))
    print("Hankel panels, samples, minimum and maximum rank",
          len(cases), 2*sum(cases), min(cases), max(cases))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all arithmetic and rank checks")
    with ctx.workprec(192):
        primorial = envelope()
        price()
    physical()
    checks()
    panel(primorial)
    repeated_position(primorial)
