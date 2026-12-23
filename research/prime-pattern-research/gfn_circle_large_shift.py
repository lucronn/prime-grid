"""Test the high-shift parity criterion, explicit supply and annual cost limits."""

from collections import Counter
from decimal import Decimal as D, localcontext
from math import gcd, isqrt, prod

import gmpy2
from flint import arb, ctx, fmpz

from gfn_circle_minimum import depth, gaussian_prime
from gfn_single_tag import HEIGHT, LOSS, PANEL, TARGET, exact_retries, nominal


L = 1 << 22
YEAR = 31_557_600
MAX_INDEX = (HEIGHT+3)//6


def norm_check(x, h, factors):
    """Use independent integer squares to recover the norm bounds on a small label."""
    n = x*x+1
    (q,) = [p for p, e in factors if e % 2]
    g, d = gaussian_prime(q, x)
    v = depth(d)
    y = isqrt(n//q)
    assert q*y*y == n and y > 1
    # Up to a sign the real part of C² is (g-Xd)/q.
    real, rem = divmod(g-x*d, q)
    assert rem == 0
    squares = sorted(((y-real)//2, (y+real)//2), key=lambda z: z % 2)
    imag, other = [isqrt(w) for w in squares]
    assert [imag*imag, other*other] == squares and imag and other % 2
    assert 2*imag*other*q == abs(d+x*g)
    u = depth(imag)
    if v == h:
        assert u >= h and n >= (4**h+1)**3
        return "tie"
    if v > h:
        assert u == h-1 and n > 2**(6*h-2)
        return "above"
    assert u == v-1 and n > 2**(6*v-4)
    return "below"


def census():
    counts = Counter()
    missed = None
    for x in range(12290, 32769, 2):
        h = depth(x)
        n = x*x+1
        prime = bool(fmpz(n).is_prime())
        ambiguous = False
        if not prime:
            factors = [(int(p), e) for p, e in fmpz(n).factor()]
            ambiguous = prod(e+1 for p, e in factors) % 4 == 2
            if ambiguous:
                counts[norm_check(x, h, factors)] += 1
                counts["three or more"] += len(factors) >= 3
        qualified = n < 1 << (6*h-2)
        if not qualified and not ambiguous:
            continue
        cutoff = (n.bit_length()+3)//6
        full = clipped = 0
        for a in range(2, x, 2):
            value = n-a*a
            if isqrt(value)**2 == value:
                full ^= 1 << depth(a)
                clipped ^= 1 << min(depth(a), cutoff+1)
        if not qualified:
            counts["outside collisions"] += full == 0
            if not full and missed is None:
                missed = x, n, factors
            continue
        assert (full == 0) == prime == (clipped == 0)
        counts["eligible"] += 1
        counts["prime"] += prime
        counts["eligible ambiguous"] += ambiguous
        counts["circle positions"] += x//2-1
        for divisor in range(3, x+1, 2):
            counts["early odd divisions"] += 1
            if n % divisor == 0:
                break
    print("Census", dict(counts), "first outside collision", missed)
    assert missed and counts["eligible ambiguous"] and counts["three or more"]


def supply():
    bottom = (256*3256033567)**2
    top = (256*3536515888)**2
    first = (bottom+(1 << 27)-1) >> 27
    last = first+24_000_000-1
    assert bottom <= first << 27 < last << 27 <= top
    rejected = set()
    for power in range(2, last.bit_length()+1):
        if not fmpz(power).is_prime():
            continue
        start = int(gmpy2.iroot(first-1, power)[0])+1
        stop = int(gmpy2.iroot(last, power)[0])
        for root in range(start, stop+1):
            if gcd(root, 6) == 1:
                rejected.add(root**power)
    count = (last-first+1)//3-len(rejected)
    assert count >= 7999900 and all(first <= d <= last for d in rejected)
    for d in (first, last):
        base = arb(d << 27)
        bits = (L*base.log()/arb(2).log()).floor().unique_fmpz()+1
        digits = (L*base.log()/arb(10).log()).floor().unique_fmpz()+1
        assert bits <= HEIGHT and digits >= 100_000_000
        assert base**L+1 < arb(2)**bits and base**L+1 < arb(10)**digits
        print("Shift 27 boundary D, bits, digits", d, bits, digits)
    print("Raw supply, exclusions, net", 8_000_000, sorted(rejected), count)
    return count


def sign_certificates():
    counts = Counter()
    for exponent in (4, 8):
        for shift in range(2, 7):
            f = 1 << (shift*exponent)
            for d in range(1, 122, 2):
                if d % 3 == 0:
                    continue
                n = (d << shift)**exponent+1
                if n >= f**3:
                    continue
                sign = pow(3, (n-1)//2, n) == n-1
                s = ((n-1)//f) % f
                product = (n-1)//(f*f)
                disc = s*s-4*product
                square = disc >= 0 and isqrt(disc)**2 == disc
                obstruction = product > 0 and square
                counts["zero product square"] += product == 0 and square
                if obstruction:
                    assert (s-isqrt(disc)) % 2 == 0
                assert (sign and not obstruction) == bool(fmpz(n).is_prime())
                counts["checked"] += 1
                counts["accepted"] += sign and not obstruction
                counts["cube only"] += n >= (f+1)**2
                counts["positive obstruction"] += obstruction
    # Exercise the sum bound directly on small products, without an Euler premise.
    for f in (8, 16, 32):
        for a in range(1, 2*f):
            for b in range(1, 2*f):
                if (a+b) % 2 == 0:
                    continue
                n = (1+f*a)*(1+f*b)
                s = (n-1)//f % f
                if n < f**3:
                    assert a+b == s
                    product = (n-1)//(f*f)
                    assert product > 0 and s*s-4*product == (a-b)**2
                    counts["sum checks"] += 1
                else:
                    counts["sum aliases"] += a+b != s
    assert counts["sum aliases"] and counts["cube only"]
    print("Order certificate controls", dict(counts))


def prices(shift, cutoff, count):
    assert exact_retries(1) == 8
    h = shift*(L//2)
    assert HEIGHT < 6*h-2 and MAX_INDEX < h
    full_degree = (HEIGHT-1)//2
    clipped_degree = MAX_INDEX+1
    risk = D(count)*clipped_degree/(1 << 64)
    print("Shift, h, degree cap, full and clipped risks", shift, h, clipped_degree,
          D(count)*full_degree/(1 << 64), risk)
    assert risk < D(".0001")
    plain = shift*L-1
    mixed = HEIGHT-2-plain
    for density in ("1", ".99"):
        p = nominal(HEIGHT, cutoff)*arb(density)
        threshold = arb(str(TARGET+risk))
        rows = int(((1-threshold).log()/(1-p).log()).ceil().unique_fmpz())
        assert 1-(1-p)**(rows-1) < threshold < 1-(1-p)**rows and rows <= count
        loss = arb(str(LOSS+risk))
        net = 1-(1-p)**rows-loss
        print("Density, rows, net and full occupancy", density, rows, net.str(14),
              (1-(1-p)**count-loss).str(14))
        for m, t in PANEL:
            primary = m*mixed+t*plain+D("51851.492421711598")
            retry = 4625+D("1.05")*((1 << 20)*m+D("58.055971")+D("21.21948519")
                                     +3*D("32.161051"))
            fixed = primary+8*retry+10800+D("2911279.907665")
            print("Mixed ms, fixed s and allowance", m*1000, round(fixed, 6),
                  round((YEAR-fixed)/rows, 9))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact checks")
    with ctx.workprec(192), localcontext() as context:
        context.prec = 55
        census()
        sign_certificates()
        rows = supply()
        prices(48, 32, 6_151_504)
        prices(27, 23, rows)
