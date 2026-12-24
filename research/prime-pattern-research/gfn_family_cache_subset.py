"""Old and new field sets may differ. Count both sides of one prime-test square."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt, prod

from flint import arb, ctx

from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_check import GUARD, N
from gfn_discovery_parity_grid import HIGH, LOW, PRIMES
from gfn_discovery_parity_kernel import plan as first
from gfn_family_cache_codec import exact_bits
from gfn_family_cache_cut import OUTPUT, QMAX, QMIN, residue


def bounds():
    """Upper bounds on off-diagonal collisions per input, raised to power N."""
    assert N == 2**21 and 2**158 < LOW < HIGH < 2**159
    assert QMIN < min(PRIMES) and max(PRIMES) < QMAX
    assert GUARD == F(995, 1000)
    assert all((q-1) % (2*N) for q in PRIMES[:6])
    # Number of possible image indices. At most 2^15 small primes, each
    # with fewer than 2^25 exponent choices. Charge one bit per larger prime
    # occurrence including repetitions.
    assert 1+(159*N+1)//22 < 2**25
    assert 25*2**15+F(159*N+1, 37) < 5*N
    assert 2*F(22, 7)*F(11, 4) < F(42, 10)**2
    assert 1+F(8, 65536)+F(2*10_800_829, LOW) < OUTPUT
    root = isqrt(N)+1
    for copies in (1, 2):
        for k in (1, 2):
            q, u = QMIN**k, QMIN**(6-k)
            zero = 32*F(21, 10)*copies*(1+F(N, 2))/q
            other = 32*(2*copies*OUTPUT*HIGH/(q*u) + F(N*copies, q)
                        + 2*N*OUTPUT/u + N*N*root*OUTPUT/u)
            assert zero+other < F(1, 2)
            print("Width, old fields, zero and nonzero rates",
                  copies, k, float(zero), float(other))
        for k in (3, 4, 5):
            q, u = QMIN**k, QMIN**(6-k)
            choices = F(copies*HIGH, q)+1
            if k == 3:
                rate = choices*F(2500, q)
            else:
                rate = choices*(2*OUTPUT/u+F(N, q))
            assert rate < F(1, 64)
            print("Width, old fields, off-diagonal rate", copies, k, float(rate))

    # A fixed linear observation lets the hidden difference range over
    # at most q^(3N/5) vectors. Bound both resulting terms separately.
    for copies in (1, 2):
        visible = (copies*638+1)*2*OUTPUT
        hidden = (copies*638+1)*F(N, 2**149)
        assert visible**5 < F(7, 10)**5*QMIN**2
        assert hidden**5*QMAX**3 < F(1, 100)**5
    print("Rank fraction 2/5, collision rate below .71")


def certify(p):
    """Only the smallest output product can be binding for each fixed input."""
    fields = [q for q, *_ in p.fields]
    c = p.radix
    assert len(set(fields)) == 11 and set(fields) <= set(PRIMES)
    assert all(pow(c, N, q) != q-1 for q in fields)
    assert c == p.d*p.s and p.s > 2**149 and p.d <= 638
    assert c % 2 == 0 and c % 3
    total = fallback = 0
    for k in range(1, 6):
        u = prod(sorted(fields)[:6-k])
        products = [prod(subset) for subset in combinations(fields, k)]
        for copies in (1, 2):
            width = copies*c
            for q in products:
                bits, full = exact_bits(c, q, copies)
                if not full:
                    assert k == 5
                    size = (width+2*q-1)//(2*q)
                    slots = width-2*q*(size-1)
                    mass = F(slots*size, width)
                    rate = (F(width, q)+1)*(2*OUTPUT/u+F(N, q))
                    assert rate*4 < mass
                    lower = N*arb(size).log()+(arb(1)-arb(2)**-17).log()
                    assert lower > (bits-1)*arb(2).log()
                    fallback += 1
                total += 1
    assert total == 2*(11+55+165+330+462)
    print("d, fixed input checks, maximal-fiber refinements", p.d, total, fallback)


def tiny():
    """Group by an observed sum of two next words, then verify a direct count."""
    stats = Counter()
    for c, n, q, u in ((4, 2, 3, 5), (8, 2, 3, 7), (8, 2, 7, 3), (4, 4, 3, 7)):
        modulus = c**n+1
        assert gcd(modulus, 24*q*u) == 1
        for a in (1, 3):
            fibers = {}
            for x in product(range(-c, c), repeat=n):
                t = 2*a*residue(x, c, modulus)**2 % modulus
                z = tuple(t//c**j % c for j in range(n)) if t < modulus-1 else (-1,)+(0,)*(n-1)
                key = tuple(v % (2*q) for v in x), (z[0]+z[1]) % u
                fibers.setdefault(key, []).append((x, z))
            pairs = 0
            for group in fibers.values():
                for (x, z), (y, new) in combinations(group, 2):
                    delta = [(b-a0)//(2*q) for a0, b in zip(x, y, strict=True)]
                    v = residue(delta, c, modulus)
                    change = [b-a0 for a0, b in zip(z, new, strict=True)]
                    kernel = [t % u for t in change]
                    assert not (kernel[0]+kernel[1]) % u
                    w = [(t-r)//u for t, r in zip(change, kernel, strict=True)]
                    diff = 8*a*q*v*(residue(x, c, modulus)+q*v)
                    assert (residue(kernel, c, modulus)+u*residue(w, c, modulus)-diff) % modulus == 0
                    stats["wrong output modulus"] += (u-q)*residue(w, c, modulus) % modulus != 0
                    stats["hidden differences"] += any(kernel)
                    stats["full matches"] += not any(kernel)
                    pairs += 1
            assert 2*pairs == sum(len(g)*(len(g)-1) for g in fibers.values())
            stats["pairs"] += pairs
    assert min(stats.values()) > 0
    print(dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable bounds and checks")
    bounds()
    with ctx.workprec(192):
        for plan in (first(), second()):
            certify(plan)
    tiny()
