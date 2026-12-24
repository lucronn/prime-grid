"""Collision and message-size certificates for cached prime-test field planes."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, prod

from flint import arb, ctx, fmpz

from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_check import GUARD, RATIO
from gfn_discovery_parity_grid import HIGH, LOW, N, PRIMES
from gfn_discovery_parity_kernel import plan as first


def constants():
    assert N == 1 << 21 and 2**158 < LOW < HIGH < 2**159
    assert GUARD == F(995, 1000) and RATIO == 5450
    assert len(PRIMES) == 64 and 810_000_000 < min(PRIMES) < max(PRIMES) < 1_104_000_000
    # E||V delta||^2 <= N^2 (C/Q)^2 / 12 for independent half-unit jitter.
    # The ball after Markov and the triangle inequality has volume
    # at most (sqrt(2 pi e) (sqrt(N/6)+2) C/Q)^N.
    assert N <= 6*592**2
    assert 2*F(22, 7)*F(11, 4)*(592+2)**2 < 2500**2

    # Width 2C starts at -C. Width C starts at -floor(32764 C/65536).
    # The second interval redraws to itself at the legal draw 32764.
    for copies, mean in ((2, F(1, 2*LOW)), (1, F(4, 65536)+F(1, 2*LOW))):
        assert N*mean**2 < 1
        assert F(copies**2, 12)+mean**2 < F(1, 3)+F(1, 10**10)
        assert 2+2*mean**2 < 3
    # Each square coefficient has <=2 self-products and <=N/2 independent
    # doubled pairs. Drop the self-products and the absolute pair mean.
    variance = 2*N*(F(1, 3)+F(1, 10**10))**2
    gap = GUARD*RATIO-3
    exponent = gap**2/(2*(variance+gap))
    assert exponent > 31
    term = total = F(1)
    for i in range(1, 61):
        term *= F(31, i)
        total += term
    assert total > 2*N*2**22
    print("Bernstein exponent, guard failure below", float(exponent), "2^-22")


def log_floor(ratio):
    """Floor of N times the binary logarithm, including exact binary powers."""
    u, v = ratio.numerator, ratio.denominator
    if u & (u-1) == 0 and v & (v-1) == 0:
        return N*(u.bit_length()-v.bit_length())
    result = (N*(arb(u)/v).log()/arb(2).log()).floor().unique_fmpz()
    assert result is not None
    return int(result)


def interval(k, c, q, copies, choices):
    """Bit bounds, with the selector and the incoming parity provided for free."""
    width = copies*c
    assert 2*q < width and q % 2 and copies in (1, 2)
    # At most copies^N preimages per residue, (width/Q+1)^N differences.
    # At most 2*rho^N ordered off-diagonal collisions per input on average.
    rho = F(2500*(width+q), q*q)
    aliases = F(width, 2*q)
    selector = (choices-1).bit_length()
    if k == 2:
        # Apply Cauchy separately for each selected cache on its successful
        # inputs. Sum the bounds, allowing the decoder to know the selector.
        assert rho > 1 and aliases/rho > F(q, 5001)
        low = log_floor(aliases/rho)-4-2*selector
    else:
        power = {3: 6, 4: 65, 5: 124}[k]
        assert rho < F(1, 2**power)
        assert 2*choices < 2**22 and power*N >= 44
        low = log_floor(aliases)-1-selector
    # Send either the output digits modulo Q or a mixed-radix input alias.
    alphabet = min(q, (width+2*q-1)//(2*q))
    high = -log_floor(F(1, alphabet))
    assert 0 < low <= high
    if k >= 3:
        assert 100*(high-low) < N
    return low, high


def bounds():
    # For k=2 the lower bound increases with Q and C, the direct upper
    # bound increases with Q. For k>=3 both bounds increase with C/Q.
    for copies in (2, 1):
        for k in range(2, 6):
            choices = comb(11, k)
            small = prod(sorted(PRIMES)[:k])
            large = prod(sorted(PRIMES)[-k:])
            interval(k, HIGH, small, copies, choices)
            low_q = small if k == 2 else large
            low = interval(k, LOW, low_q, copies, choices)[0]
            high = interval(k, HIGH, large, copies, choices)[1]
            print("Grid, width/C, k, adaptive bit bounds", copies, k, low, high)

    for p in (first(), second()):
        fields = [q for q, *_ in p.fields]
        assert len(set(fields)) == 11 and set(fields) <= set(PRIMES)
        assert LOW <= p.radix <= HIGH and p.radix % 2 == 0
        start = -(32764*p.radix//65536)
        for x in (start-1, start, start+p.radix-1, start+p.radix):
            draw = (65536*x+32764*p.radix)//(65536*p.radix)
            assert (draw == 0) == (start <= x < start+p.radix)
        for k in range(2, 6):
            choices = comb(11, k)
            products = [prod(row) for row in combinations(fields, k)]
            assert len(set(products)) == choices
            for copies in (2, 1):
                rows = [interval(k, p.radix, q, copies, choices) for q in products]
                low, high = (min(values) for values in zip(*rows, strict=True))
                print("Plan, width/C, k, choices, adaptive bit bounds",
                      p.d, copies, k, choices, low, high)
        assert prod(fields[:5]) == p.s
        print("Five S fields, raw fixed cache", interval(5, p.radix, p.s, 2, 1))


def toy(n, c, prime):
    """Exhaust all inputs and count matching old and new words in a toy ring."""
    modulus, q, d = c**n+1, 3, 2
    assert bool(fmpz(modulus).is_prime()) == prime and gcd(q, modulus) == 1

    def evaluate(x):
        return sum(v*c**i for i, v in enumerate(x)) % modulus

    def digits(z):
        if z == modulus-1:
            return (-1,)+(0,)*(n-1)
        return tuple(z//c**i % c for i in range(n))

    # This nonzero small V has a nontrivial kernel in the composite toys.
    v = next((z for z in product(range(-2, 3), repeat=n)
              if any(z) and 1 < gcd(evaluate(z), modulus) < modulus), None)
    assert (v is None) == prime
    if v is not None:
        counts = Counter(evaluate(v)*i % modulus for i in range(modulus))
        assert len(set(counts.values())) == 1 and len(counts) < modulus

    for a in (1, 3):
        assert gcd(4*a*d, modulus) == 1
        seen = {}
        fibers, residues = Counter(), Counter()
        pairs = wrap_damage = parity_damage = 0
        for x in product(range(-c, c), repeat=n):
            t = evaluate(x)
            residues[t] += 1
            z = digits(a*d*t*t % modulus)
            key = (tuple(v % (2*q) for v in x), tuple(v % q for v in z))
            fibers[key] += 1
            parity_damage += int((x[0]+q < c) and (x[0]+q) % 2 != x[0] % 2)
            for u, y in seen.setdefault(key, []):
                v = tuple((s-r)//(2*q) for s, r in zip(x, u))
                w = tuple((s-r)//q for s, r in zip(z, y))
                assert any(v) and max(map(abs, v))*q <= c and max(map(abs, w))*q <= 2*c
                other = tuple(r+q*s for r, s in zip(u, v))
                signed = [0]*n
                cyclic = [0]*n
                for i, left in enumerate(v):
                    for j, right in enumerate(other):
                        h = (i+j) % n
                        term = 4*a*d*left*right
                        signed[h] += -term if i+j >= n else term
                        cyclic[h] += term
                assert evaluate(w) == evaluate(signed) == 4*a*d*evaluate(v)*evaluate(other) % modulus
                wrap_damage += evaluate(cyclic) != evaluate(w)
                pairs += 1
            seen[key].append((x, z))
        assert max(residues.values()) <= 2**n
        assert 2*pairs == sum(f*(f-1) for f in fibers.values())
        assert pairs and parity_damage
        if c == 8:
            assert wrap_damage
        print("Toy n, C, multiplier, ordered collisions, wrong wraps, changed parities",
              n, c, a, 2*pairs, wrap_damage, parity_damage)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable collision and guard checks")
    constants()
    with ctx.workprec(192):
        bounds()
    for size in (2, 4):
        toy(size, 4, True)
        toy(size, 8, False)
