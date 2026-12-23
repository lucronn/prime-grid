"""Cyclic projections of the regular square-and-triangle readout."""

from collections import Counter
from math import factorial, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_fareypool import FIRST, SIZE, U


R = U-1
M = 2*R+3


def triangular(b):
    return b*(b+1)//2


def word(s):
    return (29*s*s-5)//8


def hasse_rows(bits):
    """Packed Hasse coefficients of the partial triangular progression."""
    period = 1 << bits
    length = 1535*pow(3, -1, 2*period) % (2*period)
    table = [0]*period
    for j in range(length):
        h = (32+261*triangular(j)) % period
        table[h] ^= 1+2*h
    for k in range(bits):
        gap = 1 << k
        for base in range(0, period, 2*gap):
            for i in range(base, base+gap):
                table[i] ^= table[i+gap]
    return table


def jets():
    rows = hasse_rows(17)
    pivots = {}
    positions = []
    for index, bits in enumerate(rows[:19]):
        while bits:
            b = bits.bit_length()-1
            if b not in pivots:
                pivots[b] = bits
                positions.append(index)
                break
            bits ^= pivots[b]
    assert positions == [*range(17), 18]
    offsets = [next(j for j, bits in enumerate(rows) if bits >> k & 1) for k in range(18)]
    print("Joint pivot positions, individual offsets", positions, offsets)
    checked = 0
    for m in (6, 7, 8, 9):
        size = 1 << m
        for start in (0, 3*size):
            hs = [word(FIRST+6*i) for i in range(start, start+size)]
            for j in range(size//2+19):
                result = 0
                for h in hs:
                    if h & j == j:
                        result ^= 1+2*(h % 4)
                expected = 0 if j < size//2 else rows[j-size//2] % 8
                assert result == expected
                checked += 1
    print("Direct binomial-jet checks", checked)


def period(r, last):
    """A period 8D times an odd multiplier, rejecting the one possible wrap."""
    initial = 29*last**2//24+1
    modulus = 29**2
    residue = 28*pow(24*pow(2, 2*r+3, modulus), -1, modulus) % modulus
    residue += modulus*((1-residue)*pow(modulus, -1, 6) % 6)
    length = initial+(residue-initial) % (6*modulus)
    assert length % 6 == 1 and 24*length > 29*last**2
    assert 24*pow(2, 2*r+3, modulus)*length % modulus == 28
    return length


def folded_product(left, right, modulus, targets):
    a = Counter(i % modulus for i in left)
    b = Counter(j % modulus for j in right)
    return [sum(c*b[(k-i) % modulus] for i, c in a.items()) % 2 for k in targets]


def alias_free():
    squares = {a*a % 29 for a in range(29)}
    residues = sorted(a for a in range(0, 87) if a % 3 == 1 and
                      a % 29 in squares and (1-8*a) % 29 in squares)
    assert len(residues) == 8
    tag = {a: i for i, a in enumerate(residues)}
    print("Square classes mod 87", residues)
    checks = 0
    for r in (0, 1, 2, 3):
        for start in (1, 7, 25):
            labels = list(range(start, start+36, 6))
            targets = [29*(s << r)**2 for s in labels]
            high = targets[-1]
            direct = [prod(e+1 for p, e in fmpz(8*k+1).factor())//2 % 2 for k in targets]
            left = [a*a for a in range(1, isqrt(high)+1) if a % 3]
            right = [triangular(b) for b in range(1, isqrt(2*high)+1, 3)
                     if triangular(b) <= high]
            P = period(r, labels[-1]) << (2*r+3)
            assert folded_product(left, right, P, targets) == direct
            width = 1+(2*high-targets[0])//87
            packed = [8*(x//87)+tag[x % 87] for x in left if x % 87 in tag]
            opposite = []
            for x in right:
                a = (29-x) % 87
                if a in tag:
                    opposite.append(8*((x+a-29)//87)-tag[a])
            assert folded_product(packed, opposite, 8*width, [8*(k//87) for k in targets]) == direct
            checks += len(targets)
    print("Two exact folds checked against divisor counts", checks)
    last = FIRST+6*(SIZE-1)
    ell = period(R, last)
    assert ell < 2**58
    print("Full interval odd period multiplier", ell)


def sieve_bounds():
    reciprocal = arb(2)**(arb(104)/512)*arb(513).log()-arb(5)/6+arb(1)/16
    assert reciprocal < arb("6.5")
    assert (-arb(65)/8).exp() > arb(2)**-12
    assert 13**24*2**14 < 2**24*factorial(24)
    assert 2315-13 == 2302 and 23*100+1 == 2301
    assert 2*R-2315 == 332_190_489 and R-2377 == 166_094_025
    print("Reciprocal sum upper bound", reciprocal.str(14))


def prime_list():
    values = []
    p = 2**50
    p += (17-p) % 24
    while len(values) < 96:
        if fmpz(p).is_prime():
            values.append(p)
        p += 24
    assert values[-1] < 2**51
    return values


def square_classes(primes):
    bound = 1 << 15
    divisor = [0]*bound
    for p in range(5, bound, 2):
        if p % 3 and not divisor[p]:
            for j in range(p, bound, 2*p):
                divisor[j] = p
    sets = set()
    for q in range(1, bound, 2):
        while q % 3 == 0:
            q //= 3
        support = []
        while q != 1:
            p = divisor[q]
            support.append(p)
            while q % p == 0:
                q //= p
        if support:
            sets.add(tuple(support))
    masks = {}
    full = (1 << len(primes))-1
    last = 0
    for support in sets:
        classes = [full]
        for p in support:
            if p not in masks:
                masks[p] = sum(1 << i for i, v in enumerate(primes)
                               if pow(v, p//2, p) == 1)
            mask = masks[p]
            classes = [x & y for x in classes for y in (mask, full ^ mask)]
        assert all(classes)
        last = max(last, max((c & -c).bit_length() for c in classes))
    print("Odd prime sets, largest first witness index (1-based)", len(sets), last)


def concrete_alias(primes):
    r, s, P = 48, 7, 160
    D = 4**r
    k = 29*D*s*s
    n = 8*k+1
    for p in primes:
        low = isqrt((n-8*D)//p)+1
        high = isqrt((n-1)//p)
        for v in range(low, min(low+24*P, high+1)):
            if (p*v*v-n) % (24*P):
                continue
            for z in range(v, high+1, 24*P):
                if z > 2**24 and z != p and fmpz(z).is_prime():
                    j = (p*z*z-1)//8
                    assert k-D < j < k and j % (3*P) == k % (3*P)
                    assert j//(8*D) == k//(8*D)
                    assert fmpz(8*j+1).divisor_sigma(0) == 6
                    print("Reduced alias p, v, k, j", p, z, k, j)
                    return
    raise AssertionError("No alias")


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    jets()
    alias_free()
    sieve_bounds()
    primes = prime_list()
    square_classes(primes)
    concrete_alias(primes)
    print("Internal CPU", process_time()-start)
