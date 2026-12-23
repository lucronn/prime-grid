"""Square diagonals for the finite TF25 selector in trit_index.md."""

from fractions import Fraction as F
from math import factorial, isqrt, prod

from cf_sieve import prime_quotients
from cubic_orientation import crt
from probe import HI
from structure import primes_through
from word_sigma import BLOCK, C, DEPTH, J, LOW_BITS, S, SMALL, TAKE
from word_sigma_rank import CUT, WIDTH


def auxiliary_primes():
    # Above TF25, 5 mod 8 gives both a wrong sign and an explicit root of -1.
    trial = primes_through(isqrt(2*BLOCK))
    assert C > BLOCK and all(C % p for p in trial)
    result = []
    for r in range(BLOCK+5, 2*BLOCK, 8):
        if all(r % p for p in trial if p*p <= r):
            root = pow(2, r*(r-1)//4, r*r)
            assert (root*root+1) % (r*r) == 0
            result.append((r, root))
            if len(result) == WIDTH:
                break
    assert len(result) == WIDTH
    print("auxiliary count, first, last", len(result), result[0][0], result[-1][0])
    return result


def bounds():
    counts, _ = prime_quotients(DEPTH)
    primorial = sum(i*(counts[2**i]-counts[2**(i-1)]) for i in range(2, DEPTH+1))
    fixed = 2*(DEPTH+1)*WIDTH
    assert primorial+fixed < CUT
    # A subinterval of the target uses 5/4 to 7/4 of the minimum N.
    # sqrt(7/4)−sqrt(5/4)>1/8. Drop another bit for integer endpoints.
    assert F(7, 4) > F(21, 16)**2 and F(5, 4) < F(19, 16)**2
    interval = (LOW_BITS-C.bit_length())//2-4
    free = interval-(S+DEPTH+CUT)-J.bit_length()-C.bit_length()-fixed-1
    assert free > 4_000_000 and S+DEPTH+CUT+J.bit_length()+4 < LOW_BITS
    # For b=r+P*m, charge P in the diagonal CRT and shorten the cut in m.
    fixed_mask_cut = 10_000
    assert fixed < fixed_mask_cut and primorial+fixed_mask_cut < CUT
    order = 256
    assert 3*(1+DEPTH*HI) < 56
    tail = F(56**order, factorial(order))
    assert tail < F(1, 2**128)
    assert (DEPTH+2)*order+10 < free-128
    print("low CRT bits, free exponent, Bonferroni tail", primorial+fixed, free, float(tail))
    density = F(62, 1000)*prod(F(p, p-1) for p in SMALL)
    # Bound the two decreasing sums using disjoint intervals [p-2,p].
    assert F(43, 40)-F(1, 2) == F(23, 40)
    loss = F(23, 40*82)
    pv = F(43, 40)*(1+DEPTH*HI)/isqrt(BLOCK)
    mean = BLOCK*density*(1-loss-pv)-F(1, 2**90)
    assert mean > TAKE
    print("rho, log loss, PV loss, conditional mean floor",
          *(float(x) for x in (density, loss, pv, mean)))


def root_of_unit(a, bits):
    assert a % 8 == 1 and bits >= 3
    root = 1
    for k in range(3, bits):
        if (root*root-a) >> k & 1:
            root += 1 << (k-1)
    assert (root*root-a) % (1 << bits) == 0
    return root


def grids(auxiliary, fixed_mask):
    rows = swaps = forced = 0
    sieve = 43*47*53
    step = (1 << 12)*J*32
    origin = C+J*((-1-C)*pow(J, -1, 1 << 12) % (1 << 12))
    if fixed_mask:
        origin += step*((C-origin)*pow(step, -1, sieve) % sieve)
        step *= sieve
    low_modulus = 1 if fixed_mask else sieve
    for width in (1, 3, 5):
        chosen = auxiliary[:width]
        cut = (low_modulus*prod(r*r for r, _ in chosen)).bit_length()
        split = 1 << cut
        lows = []
        highs = []
        for code in range(1 << width):
            low, period = 0, low_modulus
            for i, (r, _) in enumerate(chosen):
                bit = code >> i & 1
                low = crt(low, period, bit*(r-C)*pow(step, -1, r*r), r*r)
                period *= r*r
            assert 0 <= low < split
            bits = 12+5+cut
            modulus = 1 << bits
            square = (origin+step*low)*pow(C, -1, modulus) % modulus
            w = root_of_unit(square, bits)
            w = crt(w, modulus, 1, J*C*sieve)
            modulus *= J*C*sieve
            for i, (r, root) in enumerate(chosen):
                w = crt(w, modulus, root if code >> i & 1 else 1, r*r)
                modulus *= r*r
            anchor = C*w*w
            high, remainder = divmod(anchor-origin-step*low, step*split)
            assert remainder == 0 and high > 0
            lows.append(low)
            highs.append(high)
        assert len(set(highs)) == len(set(lows)) == 1 << width
        for code, high in enumerate(highs):
            for column, low in enumerate(lows):
                n = origin+step*(high*split+low)
                assert (n-C) % sieve == 0 and (n+1) % 2**12 == 0
                if code == column:
                    assert n % C == 0 and isqrt(n//C)**2*C == n
                    rows += 1
                for i, (r, _) in enumerate(chosen):
                    if (code ^ column) >> i & 1:
                        assert n % r == 0 and n % (r*r) != 0
                        forced += 1
                    else:
                        assert n % r != 0
                swaps += 1
    print("fixed mask, diagonals, crossed cells, forced odd factors",
          fixed_mask, rows, swaps, forced)


if __name__ == "__main__":
    bounds()
    primes = auxiliary_primes()
    for fixed_mask in (False, True):
        grids(primes, fixed_mask)

