"""Unbiased carry approximation, uniform tail limits and a matched TF17 calendar."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction
from io import StringIO
from itertools import product
from math import gcd, prod
from random import Random
import sys

import prime_norm_window_wheel_signedfold as signed
from prime_norm_window_wheel_narrowfold import MAX_U, R, limit, old, parity


SHORT = 3 << 20
CONTROL = 101 << 15
END = R+(1 << 22)-1
H = 125


def cycle(n, twice_r):
    a, v = divmod(twice_r, n)
    return (n+v) << (a-1)


def ratio(new, original, end=END):
    # The monotone envelope is continuous even at the floor breakpoints.
    cuts = {2*R, 2*end}
    for n in (new, original):
        cuts.update(range((2*R//n+1)*n, 2*end, n))
    return max((Fraction(cycle(new, i), cycle(original, i)), i) for i in cuts)


def tail(n, bits, min_width, h=H):
    eps = D(2)**(-bits-1)
    rho = D(2)/n
    inv = D(2)**(-min_width)
    bias = 4*eps**2+8*rho+4*(2*inv+inv**2)
    half = 8*h*rho*(1+eps**2)/3
    return bias+half+(half**2+4*h*rho*(1+16*eps**2)).sqrt()


def physical():
    maximum, point = ratio(SHORT, CONTROL)
    factor = D(maximum.numerator)/maximum.denominator
    print("height ratio, 2r", factor, point)
    assert R//SHORT == 52 and END//SHORT == 54
    order = (101*3*5*11) << 33
    assert order % (2*SHORT) == order % (2*CONTROL) == 0
    for k in range(1, 5):
        theta = tail(SHORT, k, 52)
        print("6M bits, tail, old cap fraction", k, float(theta), float(theta*factor))
    assert tail(SHORT, 4, 52)*factor < D(".91")
    compact = D(limit(1 << 22, R, MAX_U))/(D(".99169")*2**128)
    for k in (1, 2):
        lift = tail(1 << 22, k, 39)*compact
        print("8M bits, Q fraction", k, float(lift))
        assert lift < (1 if k == 1 else D(".5"))
    assert 6*(2**128+2**66)+2**80+2**54 < 2**(52+80)
    assert 111*2**80+2**38+2**55 < 2**(52+38)
    risk = D(2)**78*D(-H).exp()
    assert risk < D("2e-31")
    print("search failure upper bound", risk)


def quantize(digit, base, k):
    return ((abs(digit) << k)+base//2)//base


def recode(digits, top, bases, k, thresholds):
    previous = 0
    output = []
    for d, radix, threshold in zip(digits, bases, thresholds):
        carry = (1 if d > 0 else -1) if threshold < quantize(d, radix, k) else 0
        output.append(d-radix*carry+previous)
        previous = carry
    return output, top+previous


def moments():
    stats = Counter()
    for k, width in product(range(1, 6), range(3, 10)):
        radix = 1 << width
        for d in range(-radix//2, radix//2):
            count = quantize(d, radix, k)
            m = 1 << k
            data = [recode([d], 0, [radix], k, [t])[0][0] for t in range(m)]
            assert 2*abs(sum(data)) <= radix
            assert 4*(m*sum(z*z for z in data)-sum(data)**2) <= (radix*m)**2
            assert sum(x != d for x in data) == count
            stats["digits"] += 1
            stats["ties"] += 2*abs(sum(data)) == radix
    print("moments", dict(stats))


def shape(n, r):
    e = [(i*r+n-1)//n for i in range(4*n)]
    bases = [1 << (e[i+1]-e[i]) for i in range(2*n)]
    return e, bases


def integer(x, top, e, r):
    return sum(v << e[i] for i, v in enumerate(x))+(top << (2*r))


def adjust(coeff, x, h, u):
    # Add the two terms coming from the recoded top, after the CRT lift.
    n = len(x)//2
    out = coeff.copy()
    for j in range(n):
        out[j] -= 2*h*x[j+n]
        out[j+n] += 2*h*(x[j]-u*x[j+n])
    out[0] += h*h*u
    out[n] += h*h*(u*u-1)
    return out


def normalize(coeff, bases, u):
    first, carry = old.scan(coeff, bases)
    first[0] -= carry
    first[len(first)//2] -= carry*u
    return old.scan(first, bases)


def check_step(digits, top, r, u, e, bases, k, table, stats):
    n = len(digits)//2
    level = 1 << r
    modulus = level*level+u*level+1
    before = integer(digits, top, e, r)
    x, h = recode(digits, top, bases, k, table)
    assert integer(x, h, e, r) == before
    stats["top changes"] += h != top
    stats["missing incoming"] += any(a != b for a, b in zip(x[:-1], digits[:-1]))
    coeff = old.direct(x, e, u)
    residues = parity(x, e, u)
    assert [z % 2 for z in coeff] == residues
    # A deliberately adequate odd lift, then an intentionally short one.
    q = max(map(abs, coeff))+1
    q += 1-q % 2
    for z, bit in zip(coeff, residues):
        a = z % q
        assert (a if a % 2 == bit else a-q) == z
    stats["short failure"] += max(map(abs, coeff)) >= 257
    corrected = adjust(coeff, x, h, u)
    assert (integer(corrected, 0, e, r)*level-before**2) % modulus == 0
    no_carry = [d-b*(1 if d > 0 else -1)*(t < quantize(d, b, k))
                for d, b, t in zip(digits, bases, table)]
    stats["incoming errors"] += (integer(no_carry, h, e, r)-before) % modulus != 0
    stats["top errors"] += (integer(x, top, e, r)-before) % modulus != 0
    out, trit = normalize(corrected, bases, u)
    assert (integer(out, trit, e, r)*level-before**2) % modulus == 0
    stats["squares"] += 1
    return out, trit


def toy():
    exhaustive = Counter()
    for n in (2, 3):
        r = 7*n+1
        e, bases = shape(n, r)
        for reverse in (False, True):
            digits = [b//2-1 if (j+reverse) % 2 else -b//2 for j, b in enumerate(bases)]
            for table in product(range(4), repeat=2*n):
                check_step(digits, 0, r, 3, e, bases, 2, table, exhaustive)
    print("exhausted", dict(exhaustive))
    rng = Random(20261220346)
    stats = Counter()
    for n in (4, 6, 8, 12, 16):
        table = [rng.randrange(16) for _ in range(2*n)]
        for r, u, top in product((8*n, 8*n+1, 9*n-1), (3, -3, 9, -9, 15, -15), (-1, 0, 1)):
            e, bases = shape(n, r)
            digits = [rng.randrange(-b//2, b//2) for b in bases]
            check_step(digits, top, r, u, e, bases, 4, table, stats)
    print("signed grid", dict(stats))


def powers():
    rng = Random(20261220346)
    stats = Counter()
    for n in (2, 3):
        table = [rng.randrange(16) for _ in range(2*n)]
        for r, sign, magnitude in product(range(9, 14), (-1, 1), range(3, 28, 6)):
            e, bases = shape(n, r)
            level = 1 << r
            u = sign*magnitude
            modulus = level*level+u*level+1
            label = all(modulus % p for p in signed.line.TRIAL if p*p <= modulus)
            stats["prime"] += label
            for base in (3, 6):
                value = base
                for index in range(2*r-2, -1, -1):
                    centered = value*level % modulus
                    if 2*centered > modulus:
                        centered -= modulus
                    digits, top = old.scan([centered]+[0]*(2*n-1), bases)
                    out, trit = check_step(digits, top, r, u, e, bases, 4, table, stats)
                    value = integer(out, trit, e, r)*pow(level, -1, modulus) % modulus
                    if index >= r-1 and (magnitude >> (index-r+1)) & 1:
                        value = value*pow(base, sign, modulus) % modulus
                assert value == pow(base, (modulus-1)//2, modulus)
                assert value == signed.signed_power(r, magnitude, base, sign)
                assert (value == modulus-1) == label
                stats["powers"] += 1
    print("powers", dict(stats))


def calendar():
    with redirect_stdout(StringIO()):
        plans, fields = signed.panels()
        counts = signed.count(plans, signed.order_hits())
    order = (101*3*5*11) << 33
    for u in plans[0]:
        primes = [p for p in fields if old.split(p, u)][:2]
        assert len(primes) == 2
        for p in primes:
            assert (p+1) % order == 0 and gcd(SHORT, (p-1)//2) == 1
        assert signed.line.height(CONTROL, R+plans[0][u]-1, u) < prod(primes)
    pos = counts[0, 17, 0]
    neg = counts[0, 17, 1]
    assert sum(pos)+sum(neg) == 11_152_124
    last = 483
    primaries = negatives = squares = 0
    miss = D(1)
    for i in range(last+1):
        upper = R+(i+1)*4096-1
        count = pos[i]+neg[i]
        primaries += count
        negatives += neg[i]
        squares += count*(2*upper-1)
        previous = 1-miss-D(".002002")
        miss *= (1-17*signed.EULER/(2*upper+1))**count
    score = 1-miss-D(".002002")-D("2e-31")
    assert previous < D(".5") <= score and primaries == 7_690_190
    assert primaries <= 2**24 and 2*upper <= 2**29
    print("queue", primaries, negatives, squares, upper, previous, score)
    raw = 2*sum(plans[0].values())
    price = signed.line.PRICE*128/(9*2**20*92)
    reference = 2*CONTROL*price
    compact = 2*SHORT*price
    table_bytes = SHORT
    read = D(table_bytes)/320_000_000_000
    fixed = D(1000)+D(raw)/1000+D(4**17)/4_000_000+20+75*86400
    fixed += D(8*(raw+primaries))/320_000_000_000+primaries+1
    fixed += D(primaries-negatives)*D(".018")+D(negatives)*D(".090")+D(".135")
    fixed += (2*upper-1)*reference
    old_seconds = fixed+squares*reference
    # Additional one-time generation and two copies are charged to the new method.
    setup = D(1)+2*read
    print("old years, gap us, table us, break-even after table us",
          old_seconds/signed.line.YEAR, (reference-compact)*10**6,
          read*10**6, (reference-compact-read-setup/squares)*10**6)
    for extra in (0, 50, 100, 200, 350):
        total = fixed+setup+squares*(compact+read+D(extra)/10**6)
        print("extra us, years, saving percent, speed", extra,
              *(f"{v:.7f}" for v in (total/signed.line.YEAR,
                                     100*(1-total/old_seconds), old_seconds/total)))


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 48
        physical()
        if "--calendar" in sys.argv:
            calendar()
        else:
            moments()
            toy()
            powers()
