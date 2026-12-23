"""Bound the local sieve gain from any of a family of multiplicative walks."""

from itertools import accumulate
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from proth_cm58momgen import primes
from proth_cm58wraplcm import LAST, SIZE
from proth_diffusion_fareyboxzeros import primes as segment

Y = 169_709
T = 176
CHI = [int(fmpz(-58).jacobi(j)) if j % 2 else 0 for j in range(232)]


def prefix():
    """Lower bound for zeta times L at 1 from Euler factors through 2^26."""
    start = 1 << 16
    product = arb(1)
    for p in primes(start):
        product *= arb(p*p)/((p-1)*(p-CHI[p % 232]))
    signs = np.array(CHI, dtype=np.int8)
    fixed = 1 << 48
    partial = 0
    lower = start
    while lower < SIZE:
        upper = min(2*lower, lower+(1 << 21))
        ps = segment(lower, upper)
        split = ps[signs[ps % 232] == 1]
        partial += int(((2*fixed)//split).sum())
        lower = upper
    value = product*(arb(partial)/fixed).exp()
    print("Euler prefix lower", value.str(12))
    assert value > 13


def rankin():
    assert sum(CHI) == 0 and max(map(abs, accumulate(CHI))) == 8
    product = arb(1)
    for p in primes(Y):
        if p != 3:
            product /= 1-1/arb(p**3).root(4)
    # A single larger prime, to the first or second power, in s^2.
    extra = 1+4*(arb(LAST).root(4)-1)+2
    print("Rankin factors", product.str(12), extra.str(12))
    assert product < 2**16 and extra < 2**10 and Y**2 > LAST


def check_l(s):
    # The remaining character sum over any prefix from a period boundary is <= 8.
    length = 232*16
    value = sum(CHI[j % 232]/arb(j)**s for j in range(1, length+1))
    upper = value+arb(8)/length
    print("L upper", upper.str(12))
    assert upper < arb("0.42")


def limit(d):
    log2 = arb(2).log()
    h = 3*d+5+2*T
    log_z = (h+26)*log2
    eps = 1/(2*log_z)
    check_l(1+eps)
    core = ((1+1/eps)*arb("0.42")/13).log()+2*eps*(log_z+3)+arb(4)/SIZE
    tail = (1+(3*d+5+T)*log2)*arb(2)**(26-T//4)
    assert T % 4 == 0 and 1+(3*d+5+T)*log2 > 4
    gain = (core+(2+arb(6)/SIZE)*tail).exp()
    print("d, H, reciprocal tail, core factor, all factors", d, h, tail.str(10),
          core.exp().str(10), gain.str(12))


def check_orders():
    """Compare the order criterion for a union of all signed dyadic collisions."""
    bases = [(a, b) for a in range(-2, 3) for b in range(-2, 3) if a or b]
    count = passed = 0
    for p in primes(600):
        if p < 5 or CHI[p % 232] != 1:
            continue
        for a, b in bases:
            x = pow(2, a, p)*pow(3, b, p) % p
            order = int(fmpz(p-1))
            for q, exponent in fmpz(p-1).factor():
                for _ in range(exponent):
                    if pow(x, order//int(q), p) != 1:
                        break
                    order //= int(q)
            assert order > 0 and (p-1) % order == 0
            left = pow(2, max(a, 0)*order)*pow(3, max(b, 0)*order)
            right = pow(2, max(-a, 0)*order)*pow(3, max(-b, 0)*order)
            assert left != right and (left-right) % p == 0
            for odd in (1, 5, 29, 29*7**2):
                values = [pow(x, odd << j, p) for j in range(p.bit_length())]
                collision = any(y in (1, p-1) for y in values)
                assert collision == (odd % (order//(order & -order)) == 0)
                count += 1
                passed += collision
    print("Reduced signed order checks and collisions", count, passed)


if __name__ == "__main__":
    ctx.prec = 128
    ctx.threads = 1
    start_time = process_time()
    check_orders()
    prefix()
    rankin()
    for depth in (0, 63, 1024):
        limit(depth)
    print("CPU", process_time()-start_time)
