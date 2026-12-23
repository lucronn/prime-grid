"""Verify forced inert primes, regulator constants and small Pell-unit analogues."""

from decimal import Decimal, getcontext
from math import isqrt
from time import process_time

U = 166_096_403
LIMIT = (1 << 26)+512
BOUND = 575_000_000_000_000


def inert_classes(p):
    coefficient = 58*pow(4, U, p) % p
    squares = {a*a % p for a in range(p)}
    return [58*(1+coefficient*(6*t+1)**2) % p not in squares for t in range(p)]


def sieve():
    primes = [p for p in range(5, 138, 2)
              if p != 29 and all(p % d for d in range(3, isqrt(p)+1, 2))]
    step = 1
    alive = [0]
    for p in primes:
        if p > 59:
            break
        inert = inert_classes(p)
        if step < LIMIT:
            alive = [t for a in alive for t in range(a, min(step*p, LIMIT), step)
                     if not inert[t % p]]
            step *= p
        else:
            alive = [t for t in alive if not inert[t % p]]
    assert step >= LIMIT and len(alive) == 2097
    late = [(p, inert_classes(p)) for p in primes if p > 59]
    witnesses = []
    for t in alive:
        a, b = [p for p, mask in late if mask[t % p]][:2]
        for p in (a, b):
            n = 1+29*(6*t+1)**2*pow(2, 2*U+1, p)
            assert pow(58*n, (p-1)//2, p) == p-1
        witnesses.append((a, b, t))
    assert max(w[0] for w in witnesses) == 127
    assert max(w[1] for w in witnesses) == 137
    print("Total, late labels, largest first pair and label", LIMIT, len(alive), max(witnesses))


def constants():
    getcontext().prec = 36
    D = Decimal
    T = D(365_240_000)
    assert 232*BOUND < T*T and T.ln() < 20
    assert (D("0.5773")-D("3.141").ln())/2+1+D(29).ln()/28+3*D(3).ln()/4 < D("1.661")
    assert T < min(3**19, 5**13, 61**5)
    assert max(4*37*25, 4*37*9*9)*43+1000 < 520_000
    for p, k in ((3, 19), (5, 13), (61, 5)):
        z = 1/D(p).sqrt()
        assert 2*z**k/(1-z) < D("0.0002")
    for group in ((59,), (127, 137)):
        density = D(7)/29
        constant = D("1.661")
        for p in group:
            density *= D(p-1)/(p+1)
            constant += 2*p*D(p).ln()/(p*p-1)
        upper = (T*density*(T.ln()+constant)+520_000)/8
        lower = (2*U+2)*D(2).ln()+D(58).ln()
        print("Inert primes, log upper, lower", group, round(upper, 3), round(lower, 3))
        assert upper < 230_200_000 < 230_258_512 < lower


def fundamental(D):
    """First norm-one convergent of the periodic continued fraction."""
    root = isqrt(D)
    shift, denominator, digit = 0, 1, root
    a, b, c, d = 1, 0, 0, 1
    while True:
        a, b, c, d = a*digit+b, a, c*digit+d, c
        if a*a-D*c*c == 1:
            return a, c
        shift = digit*denominator-shift
        denominator = (D-shift*shift)//denominator
        digit = (root+shift)//denominator


def small():
    checked = 0
    for u in range(1, 9):
        for s in range(1, 62, 6):
            S = s << u
            n = 1+58*S*S
            r = 1
            q = n
            p = 5
            while p*p <= q:
                while q % (p*p) == 0:
                    q //= p*p
                    r *= p
                p += 2
            D = 58*q
            a, b = fundamental(D)
            assert b % (1 << (u+1)) == 0 and b >> (u+1) & 1
            x, y = a, b
            k = 1
            while x < 2*n-1:
                x, y = a*x+D*b*y, a*y+b*x
                k += 1
            assert (x, y) == (2*n-1, 2*S*r)
            assert k % 2 == 1
            if a**3 > 2*n-1:
                assert k == 1
            checked += 1
    print("Pell examples", checked)


if __name__ == "__main__":
    start = process_time()
    constants()
    small()
    sieve()
    print("CPU seconds", round(process_time()-start, 4))
