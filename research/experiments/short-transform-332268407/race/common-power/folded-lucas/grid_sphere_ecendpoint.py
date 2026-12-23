"""Quarter-length endpoint and early-character checks on the split CM grid."""
from collections import Counter
from math import gcd
from time import process_time

from flint import ctx, fmpz

from cm_order import Curve, ONE
from grid_sphere_autoec import CUTOFF, LEVEL, candidate, pixels, small_primes, strikes


def exponents(level, b, excess):
    """Choose Gamma^3 | Z | Gamma^4 with |Gamma^4/Z| > 64*level."""
    assert level % 24 == 23 and b % 4 in (0, 3) and 3 <= b < level/2
    assert (level+excess) % 4 == 0 and 2**excess > (64*level)**2
    k = (level+excess)//4
    v = (b+3)//4
    u = k-v
    a = level-b
    assert u > v >= 1 and 3*u <= a <= 4*u and 3*v <= b <= 4*v
    assert 4*k-level == excess
    return u, v


def production():
    assert fmpz(LEVEL).is_prime()
    # All inequalities in each class are affine in b. Check its two endpoints.
    costs = []
    for start in (3, 4):
        for b in (start, start+4*((LEVEL//2-start)//4)):
            u, v = exponents(LEVEL, b, 81)
            costs.append(3*(u+v)-v-7)
    assert u+v == 83_048_228 and LEVEL-u-v == 249_144_603
    assert (min(costs), max(costs)) == (207_620_573, 249_144_676)
    print("Certificate steps, products low/high, producer log2 degree",
          u+v, min(costs), max(costs), LEVEL-u-v)


def denominator(n):
    """Projective denominator after 13 rational doublings of P."""
    x, z = -12, 1
    for _ in range(13):
        a = x*x % n
        b = 112*(z*z % n)
        c = x*z % n
        x, z = (a-b)**2 % n, 4*c*(a+21*c+b) % n
    return z


def early_primes():
    """Split primes in (401,65536] reaching infinity by the 13th doubling."""
    return [p for p in small_primes(65536)
            if p > CUTOFF and p % 7 in (1, 2, 4) and denominator(p) == 0]


def mark(mask, start, primes, table):
    for p in primes:
        step = p-1
        for residue in table[p]:
            offset = (residue-start) % step
            mask[offset::step] = bytes([1])*len(range(offset, len(mask), step))


def survivors(mask):
    return mask[::4].count(0)+mask[3::4].count(0)


def band_counts():
    special = early_primes()
    base = [p for p in small_primes(CUTOFF) if p > 2 and p % 7 in (1, 2, 4)]
    peers = [p for p in small_primes(1200) if p > CUTOFF and p % 7 in (1, 2, 4)]
    peers = peers[:len(special)]
    assert len(peers) == len(special) == 24
    primes = set(base+special+peers)
    assert all(pixels(primes).values())
    table = {p: strikes(p) for p in primes}
    assert table[8353] == [i+j*464 for j in range(18) for i in (415, 432)]
    block = 1 << 20
    stop = LEVEL//2+1
    totals = Counter()
    for start in range(0, stop, block):
        mask = bytearray(min(block, stop-start))
        if start == 0:
            mask[0] = 1
        mark(mask, start, base, table)
        totals["base"] += survivors(mask)
        alternate = mask.copy()
        mark(alternate, start, peers, table)
        totals["next split"] += survivors(alternate)
        mark(alternate, start, special, table)
        totals["union"] += survivors(alternate)
        mark(mask, start, [8353], table)
        totals["8353"] += survivors(mask)
        mark(mask, start, special, table)
        totals["early"] += survivors(mask)
    assert totals == {"base": 33_677_010, "next split": 32_386_248,
                      "union": 31_318_552, "8353": 33_386_669, "early": 32_366_589}
    print("Early primes", special)
    print("Survivors on the production grid", dict(totals))


def recurrence_controls():
    """Build exact examples of both terminal cases, relaxing the prime norm condition."""
    count = 0
    d = 2**18
    for j in range(1, 17):
        for w in (-4, -3, -2, -1, 1, 2, 3, 4):
            for zero in (True, False):
                if zero:
                    t, h, u = w*w, w**3, 0
                    steps = j-1
                else:
                    t, h, u = d*w*w, w, -w
                    steps = j
                k = d*t*t-2
                for _ in range(steps):
                    h, u = k*h-u, h
                x, remainder = divmod(h+u, t)
                gamma = d*h
                y = gamma*t-x
                z = gamma**3*h
                assert remainder == 0 and 0 < abs(x) <= abs(y)
                assert (1+gamma*x)*(1+gamma*y) == 1+z
                assert abs(u) < abs(h) and u == x*t-h
                left, middle = h, u
                for i in range(1, j+1):
                    right = k*middle-left
                    assert middle**2-left*right == t**3
                    assert (middle+right)**2 == t*t*(t+d*middle*right)
                    if i < j:
                        assert abs(right) < abs(middle)
                    elif zero:
                        assert middle == 0
                    else:
                        assert middle == -right != 0
                    left, middle = middle, right
                exponent = 4*j-1 if zero else 4*j+1
                nearest = (d*t*t)**exponent
                assert nearest**2 < 2*z*z < 4*nearest**2
                count += 1
    print("Exact factorization controls for both terminal cases", count)


def image(direct, conjugate, abscissa, u, v):
    """Apply the degree-two maps directly in the original twist coordinate."""
    n = direct.n
    x, z = abscissa, 1
    for operator, steps in ((direct, u), (conjugate, v)):
        root = operator.r[0]
        coefficient = operator.b[0]
        scale = operator.lam2[0]
        for _ in range(steps):
            shifted = (x-root*z) % n
            x = (x*shifted+coefficient*(z*z % n)) % n
            z = scale*(z*shifted % n) % n
    return x, z


def accepts(direct, conjugate, witness, u, v):
    """Require [Gamma/(2 lambda)]Q to have x = R-D."""
    x, z = image(direct, conjugate, witness, u-2, v-1)
    n = direct.n
    return (x-(4*direct.lam[0]-9)*z) % n == 0 and gcd(z, n) == 1


def character_checks(direct, conjugate, counts):
    """Verify early characters in three directions. Return whether any was zero."""
    n = direct.n
    roots = (7, direct.r[0], conjugate.r[0])
    nonunit = False
    for chain, expected in (((direct,), (-1, -1, 1)),
                            ((conjugate,), (-1, 1, -1)),
                            ((direct, conjugate), (1, 1, 1))):
        x, z = (-5, 0), ONE
        for _ in range(12):
            for operator in chain:
                x, z = operator.x_step(x, z)
            signs = tuple(fmpz(-3*(x[0]-root*z[0])*z[0] % n).jacobi(n)
                          for root in roots)
            if 0 in signs:
                nonunit = True
                counts["nonunit triples"] += 1
            else:
                assert signs == expected
                counts["unit triples"] += 1
    return nonunit


def reduced():
    counts = Counter()
    wheel = int(fmpz.primorial_ui(CUTOFF))
    first = None
    for level in range(239, 504, 24):
        if not fmpz(level).is_prime():
            continue
        for b in range(3, level//2+1):
            if b % 4 not in (3, 0):
                continue
            u, v = exponents(level, b, 33)
            n, real, imag = candidate(level, b)
            prime = bool(fmpz(n).is_prime())
            counts["labels"] += 1
            if gcd(imag, n) != 1:
                assert not prime
                counts["initial gcd"] += 1
                continue
            root = -real*pow(imag, -1, n) % n
            direct = Curve(n, root)
            conjugate = Curve(n, -root)
            nonunit = character_checks(direct, conjugate, counts)
            assert nonunit == (gcd(n, denominator(n)) != 1)
            if nonunit:
                assert not prime
                counts["early zero"] += 1
            if gcd(wheel, n) == 1:
                counts["screened"] += 1
                counts["early zero after screen"] += int(nonunit)
            # First try omitting the producer. Then apply the correct CM prefix.
            counts["direct seed passes"] += int(accepts(direct, conjugate, -5, u, v))
            x, z = image(direct, conjugate, -5, level-b-u, b-v)
            if gcd(z, n) != 1:
                assert not prime
                counts["prefix nonunit"] += 1
                continue
            witness = x*pow(z, -1, n) % n
            assert accepts(direct, conjugate, witness, u, v) == prime
            if prime:
                counts["primes"] += 1
                first = first or (level, b, u, v, n, witness)
    assert (counts["labels"], counts["primes"], counts["direct seed passes"]) == (736, 11, 0)
    assert (counts["unit triples"], counts["nonunit triples"]) == (19_778, 6_718)
    assert (counts["screened"], counts["early zero after screen"]) == (301, 6)
    print("Scaled grids", dict(counts))
    print("First prime and witness (L, b, u, v, N, x)", first)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    production()
    recurrence_controls()
    reduced()
    band_counts()
    print("CPU seconds", process_time()-started)
