"""A single binomial per refined stage, with a finite-seed harmonic exception bound."""

from decimal import Decimal, localcontext
from fractions import Fraction
from math import comb, gcd
from random import Random

from proth_eta_gates import COST, N, TEST, YEAR, as_decimal, depths
from proth_eta_stages import prime_floor


BITS = 2_602_664
RAW = 1 << 27
TRANSITION = 196
LAST = 166_096_418
MAX_GAP = 1_301_268


def threshold(gap):
    return 2*((1 << gap)-1)+gap


def exact_blocks(start, last):
    """Group consecutive stages of identical depth increment. Round the final cutoff up."""
    a = start
    gap = 1
    while a < last:
        while threshold(gap+1) <= a:
            gap += 1
        assert threshold(gap) <= a and gap < a
        end = min(last, threshold(gap+1))
        count = (end-a+gap-1)//gap
        yield a, gap, count
        a += count*gap


def refinement():
    a = 31
    for endpoint in depths():
        while a < endpoint:
            stop = endpoint
            if a < TRANSITION:
                gap = 1
                while threshold(gap+1) <= a:
                    gap += 1
                stop = min(stop, a+gap)
            yield a, stop
            a = stop
    while a < LAST:
        stop = min(LAST, a+MAX_GAP)
        yield a, stop
        a = stop


def bound():
    terms = list(refinement())
    assert all(b < 2*a for a, b in terms)
    assert BITS % 2 == 0 and 2*BITS+30 <= 332_192_805
    assert len(terms) == 608
    late = [(a, b-a) for a, b in terms if a >= TRANSITION]
    assert len(late) == 573 and max(d for _, d in late) == MAX_GAP
    error = Fraction()
    for a, b in terms:
        d = b-a
        if a < TRANSITION:
            assert threshold(d) <= a
            continue
        # Upper round the two negative powers to avoid million-bit denominators.
        for width in (a, BITS):
            saving = min(width-2*d-1, 240)
            assert saving > 0
            error += Fraction(RAW, a << saving)
    assert error < Fraction(1, 1 << 91)
    calls = sum(Fraction(N*31, a) for a, _ in terms)
    print("Exact endpoints", [b for a, b in terms if a < TRANSITION])
    print("Late endpoints, seed bytes, error, expected calls",
          len(late), BITS//8, float(error), float(calls))


def price(blocks, fixed, slope, inflation):
    """Bound the exponential moment with a constant upper entry rate per piece."""
    total = sum(count*(fixed+gap*slope) for _, gap, count in blocks)
    rate = Decimal("1.25")/total
    elapsed = Decimal(0)
    moment = Decimal(1)
    for a, gap, count in blocks:
        price = fixed+gap*slope
        size = (count+127)//128
        for j in range(0, count, size):
            probability = min(Decimal(1), 31*inflation/(a+j*gap))
            end = elapsed+price*min(size, count-j)
            moment += probability*((end*rate).exp()-(elapsed*rate).exp())
            elapsed = end
    assert abs(elapsed-total) < Decimal("1e-35")
    return int((N*moment.ln()+Decimal(20).ln())/rate)+1


def budgets():
    blocks = list(exact_blocks(31, LAST))
    assert len(blocks) == 24 and sum(row[2] for row in blocks) == 6_841_307
    a, gap, count = blocks[-1]
    assert a+gap*count == LAST+2
    assert 2*LAST > 332_192_835
    assert prime_floor()-Fraction(1, 20) > Fraction(53, 100)
    cost = as_decimal(COST)
    for fixed, slope in (("0.09", Decimal(0)), ("0.01", cost)):
        cap = price(blocks, Decimal(fixed), slope, Decimal("1.10"))
        assert cap < YEAR-2*TEST
        print("Fixed, seconds per bit, cap, spare", fixed, float(slope), cap, YEAR-2*TEST-cap)
    alternate = [(a, b-a, 1) for a, b in refinement()]
    tests = 332_192_833+62+(BITS+30+5)//6-1
    proof = int(cost*tests)+1
    cap = price(alternate, Decimal("0.03"), cost, Decimal("1.10"))
    assert cap < YEAR-2*proof
    print("Fresh proof, cap, spare", proof, cap, YEAR-2*proof-cap)


def end_to_end():
    compared = found = 0
    # Directly count prime survivors through a square-root cutoff on small populations.
    for start, last in ((3, 5), (4, 7), (5, 8)):
        for n in range((1 << last)+1, (1 << last)+350, 2):
            if any(n % i == 0 for i in range(2, (1 << start)+1)):
                continue
            accepted = True
            for a, gap, count in exact_blocks(start, last):
                for i in range(1, count+1):
                    y = 1 << (a+i*gap)
                    assert y < n
                    accepted = comb(n*n-1, y) % (n*n) == 1
                    assert accepted == all(n % q != 0 for q in range(2, y+1))
                    if not accepted:
                        break
                if not accepted:
                    break
            assert accepted == all(n % q for q in range(2, n))
            found += accepted
            compared += 1
    print("End-to-end inputs and primes", compared, found)


def controls():
    # Direct integer binomial against the exact denominator and its local description.
    checks = exceptions = 0
    for p in (3, 5, 7, 11, 13):
        for n in (p, p*p, p*17):
            harmonic = Fraction()
            for y in range(1, p*p):
                harmonic += Fraction(1, y)
                value = (-1)**y*comb(n*n-1, y)
                assert (value % (n*n) == 1) == (gcd(harmonic.denominator, n) == 1)
                short = sum((Fraction(1, h) for h in range(1, y//p+1)), Fraction())
                assert (harmonic.denominator % p != 0) == (short.numerator % p == 0)
                checks += 1
                exceptions += y >= p and harmonic.denominator % p != 0
    assert exceptions
    print("Binomial and denominator controls, harmonic misses", checks, exceptions)


def finite_seed():
    # Exercise an actual exceptional harmonic prime on a short interval of seeds.
    rng = Random(1027)
    p, y = 7, 42
    assert sum(Fraction(1, i) for i in range(1, y//p+1)).numerator % p == 0
    tests = hits = 0
    for width in range(1, 13):
        for _ in range(4):
            offset, step = rng.randrange(1000), 6 << rng.randrange(16)
            count = sum((offset+step*r) % p == 0 for r in range(1 << width))
            assert abs(p*count-(1 << width)) < p
            tests += 1
            hits += count
    print("Seed intervals, exceptional divisibilities", tests, hits)


if __name__ == "__main__":
    bound()
    controls()
    finite_seed()
    end_to_end()
    with localcontext() as context:
        context.prec = 55
        budgets()
