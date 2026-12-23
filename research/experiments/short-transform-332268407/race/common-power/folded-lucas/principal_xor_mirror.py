"""Bounds and independent measurements for pairing the two square lists."""

from math import gcd
from random import Random
from flint import arb, ctx, fmpz


def bound(degree, width):
    """Rigorous intervals for the Fejer error and the 3:1 resonance."""
    scale = 8/arb.pi()**2
    l1 = arb(0)
    energy = arb(0)
    third = arb(0)
    for j in range(1, width, 2):
        coef = arb(1)/j - arb(1)/width
        l1 += coef
        energy += coef**2
        if 3*j < width:
            third += coef * (arb(1)/(3*j) - arb(1)/width)
    l1 *= 4/arb.pi()
    energy *= scale
    third *= scale
    error = 2*(1-energy) + (2*degree+1)*l1**2/(1 << 17)
    print("degree, width, error, resonance", degree, width, error.str(13), third.str(13))
    if degree == 1:
        assert error < arb("0.001504") and third > arb("0.333236")
    else:
        assert degree == 511 and error < arb("0.150141")


def mismatch(n, values, mapper):
    return sum(((x*x % n) ^ ((-3*mapper(x)**2) % n)) & 1 for x in values)/len(values)


def exhaustive():
    for n in (17, 41, 113, 161, 209, 257, 377, 425, 689):
        values = range(1, (n+1)//2)
        ranked = sorted((mismatch(n, values, lambda x: u*x), u)
                        for u in range(1, n//2+1) if gcd(n, u) == 1)
        roots = {u for _, u in ranked if (u*u+1) % n == 0}
        good = {u for _, u in ranked if (9*u*u+1) % n == 0}
        assert len(roots) == len(good)
        print("small n, roots up to sign, minimum, best u", n, len(roots),
              round(ranked[0][0], 6), ranked[0][1])


def prime(residue, start):
    for n in range(start+(residue-start) % 24, start+10000, 24):
        if n % 5 != 1 and fmpz(n).is_prime():
            return n
    raise ValueError("empty prime interval")


def sample():
    # Controls with the same sieve floor and congruence, well below prize size.
    low = 1 << 34
    p = prime(17, low)
    q = prime(1, low+10000)
    r = prime(7, low+20000)
    s = prime(23, low+30000)
    rng = Random(3920231)
    for n, factors in ((p, (p,)), (p*q, (p, q)), (r*s, (r, s))):
        assert n % 24 == 17 and all(gcd(5, t-1) == 1 for t in factors)
        values = [rng.randrange(1, (n+1)//2) for _ in range(32768)]
        maps = {"identity": lambda x: x, "double": lambda x: 2*x,
                "fifth": lambda x: pow(x, 5, n)}
        if all(t % 4 == 1 for t in factors):
            root = sum(int(fmpz(t-1).sqrtmod(t))*(n//t)*pow(n//t, -1, t)
                       for t in factors) % n
            assert root*root % n == n-1
            other = root*pow(3, -1, n) % n
            maps["root"] = lambda x: root*x
            maps["root/3"] = lambda x: other*x
        observed = {name: round(mismatch(n, values, mapper), 6)
                    for name, mapper in maps.items()}
        print("sample n, factors, rates", n, factors, observed)


if __name__ == "__main__":
    ctx.prec = 96
    bound(1, 65536)
    bound(511, 256)
    exhaustive()
    sample()
