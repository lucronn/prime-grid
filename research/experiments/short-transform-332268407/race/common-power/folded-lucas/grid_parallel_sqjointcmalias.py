"""Thirteen-factor composites whose signed circle sum agrees with one to 513 bits."""
from math import prod
from time import process_time

from flint import ctx, fmpz


FACTORS = ((1, 2), (3, 2), (1, 4), (5, 2), (1, 6), (7, 2))


def multiply(z, w):
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c


def build():
    primes = [a*a+b*b for a, b in FACTORS]
    assert primes == [5, 13, 17, 29, 37, 53]
    assert all(fmpz(q).is_prime() for q in primes)
    h = prod(primes)
    g = (1, 0)
    points = [(1, 0)]
    for a, b in FACTORS:
        g = multiply(g, (a, b))
        # All three allocations of the two copies of this split prime.
        choices = ((a*a+b*b, 0), (a*a-b*b, 2*a*b), (a*a-b*b, -2*a*b))
        points = [multiply(z, w) for z in points for w in choices]
    A, B = multiply(g, g)
    D = prod(3*a*a-b*b for a, b in FACTORS)
    assert g == (2889, -7382) and h == 62_840_245
    assert (A, B, D) == (-46_147_603, -42_653_196, -100_179_651)
    assert A*A+B*B == h*h and B % 8 == 4
    assert len(set(points)) == 3**6
    print("g, h, A, B, D", g, h, A, B, D)
    return h, A, B, D, points


def check(bits, offset, valuation, h, A, B, D, points):
    # g² divides 1+iY iff AY=B mod h². At prime cores on Y=Y0+8h²j,
    # the weighted sum is S0+8BDj with step of binary valuation five.
    Y0 = 8*((B*pow(8*A, -1, h*h)) % (h*h))
    S0 = D*((A+B*Y0)//(h*h))
    assert (Y0, S0) == (22_236_510_393_293_032, 24_061_460_636_792_865)
    assert S0 % 32 == 1
    period = 1 << (bits-5)
    residue = ((1-S0)//32 * pow(D*(B//4), -1, period)) % period
    Y = Y0+8*h*h*(residue+offset*period)
    n = Y*Y+1
    p, remainder = divmod(n, h*h)
    assert not remainder and Y % 8 == 0 and p > h
    start = process_time()
    assert fmpz(p).is_prime()
    elapsed = process_time()-start

    # Fix one orientation of the core and normalize both coordinate signs.
    core = ((A+B*Y)//(h*h), (A*Y-B)//(h*h))
    assert multiply(core, (A, B)) == (1, Y)
    assert core[0] % 4 == 1 and core[0]**2+core[1]**2 == p
    pairs = set()
    for z in points:
        x, y = multiply(z, core)
        assert x % 2 and y and x*x+y*y == n
        pairs.add((abs(x), abs(y)))
    assert len(pairs) == 729 and (1, Y) in pairs
    second = sum(y % 8 == 4 for x, y in pairs)
    score = sum(x if x % 4 == 1 else -x for x, y in pairs)
    assert second == 363 and (len(pairs)-8*second) % 32 == 1
    assert score == D*core[0] == S0+8*B*D*(residue+offset*period)
    power = 1 << valuation
    assert valuation >= bits and (score-1) % (2*power) == power
    print("K, offset, exact valuation, Y bits, p bits, n bits, n digits, prime CPU ms",
          bits, offset, valuation, Y.bit_length(), p.bit_length(), n.bit_length(),
          len(str(n)), round(1000*elapsed, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    begin = process_time()
    data = build()
    for example in ((64, 10, 65), (128, 55, 128), (256, 58, 256), (512, 171, 513)):
        check(*example, *data)
    print("Total CPU seconds", round(process_time()-begin, 3))
