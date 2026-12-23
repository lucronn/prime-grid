"""Check the exponents in a finite GRH support bound and two short examples."""

from itertools import count
from math import gcd, prod

import gmpy2 as mp
from flint import arb, ctx, fmpz

from gfn_symbol_product import A, projected_row
from structure import primes_through


LIMIT = 68299
TOTAL_BITS = 165725000
AXES = (2, 3, 5, 7)


def interval(label, log_x_floor, degree_bits, narrow_bits):
    """Divide the Li lower bound and the endpoint errors by sqrt(X)."""
    # Width >= X/2^narrow_bits, ln(2X) < 2^28, n < 2^degree_bits.
    # Both normalized errors together are below 2^(degree_bits+31)*sqrt(X).
    margin = log_x_floor//2-narrow_bits-28-degree_bits-31
    primes = log_x_floor-narrow_bits-28-degree_bits-1
    assert margin > 1 and primes > 20
    print(label, "margin in bits, class cardinality exceeds 2^", margin, primes)


def bounds():
    primes = primes_through(LIMIT)
    bits = prod(primes).bit_length()
    assert (len(primes), bits) == (6796, 98099)
    assert prod(primes[2:11]) > 2**32
    low = arb(3256033567 << 8).log()/arb(2).log()*2**23
    high = arb(3536515888 << 8).log()/arb(2).log()*2**23
    assert 332192806 < low < high < 333192839
    # All possible endpoints obey 2^16 < log y < 2^28.
    assert 199999*arb(2).log() > 2**16 and 333192840*arb(2).log() < 2**28
    # With m=3A the extension per radical is m/2 < 2^25.
    overhead = bits+2+25*len(primes)
    assert overhead == 268001
    rd_bits = TOTAL_BITS+overhead+49050
    assert rd_bits*arb(2).log() < 2**27
    bracket = (1/(2*arb.pi())+arb(3)/2**16)*2**27
    bracket += 2**28/(8*arb.pi())+1/(4*arb.pi())+arb(6)/2**16
    assert bracket < 2**29
    print("Prime count, primorial bits, log root discriminant bits cap", len(primes), bits, rd_bits)
    interval("Small factor", 200000, bits+24, 0)
    # h+t is the only dependence on the two observed widths.
    interval("Large factor", 332192806-200001, overhead+TOTAL_BITS-1, 3)
    assert 332192806//2 == 166096403
    # W0 < 2^80, conductor divides W0 * P * 2^23, d<=9, m|W0.
    degree = 80+bits+23+9*79
    assert degree == 98913
    interval("Balanced", 166096403, degree, 82949200+4)
    print("Low dyadic bits, corresponding leading bits", 8*2**23, TOTAL_BITS-8*2**23)


def first_prime():
    for q in count(1001, 16):
        assert q % 16 == 9
        if (q % 3, q % 5, q % 7) == (2, 2, 4) and fmpz(q).is_prime():
            return q


def match(shift, first):
    base = 35 << shift
    n = base**4+1
    assert fmpz(n).is_prime() and n % first and gcd((first-1)//A, 210) == 1
    true_beta, target = projected_row(n, base, AXES, AXES)
    assert true_beta == base
    beta, row = projected_row(first, base, AXES, AXES)
    assert beta != base % first
    required = tuple((t-s) % A for t, s in zip(target, row, strict=True))
    modulus = (1 << 16)*105
    residue = n*pow(first, -1, modulus) % modulus
    residue = next(c for c in range(residue, 3*modulus, modulus) if c % 9 == 4)
    step = 3*modulus
    width = n.bit_length()-12
    boundary = n >> width << width
    direction = 1 if 2*(n-boundary) < 1 << width else -1
    position = (n-first*residue)//(first*step)
    q = residue+position*step
    if direction == 1:
        q += step
    probable = passes = 0
    for index in range(1, 200001):
        candidate = first*q
        if (abs(candidate-n) << 14) > n:
            break
        assert direction*(candidate-n) > 0 and candidate % modulus == n % modulus
        assert candidate >> width == n >> width
        assert (q-1) % 24 == 0 and gcd((q-1)//24, 210) == 1
        # Screen by necessary conditions before proving any auxiliary prime.
        if mp.is_prime(q):
            probable += 1
            rough = (q-1)//24
            image = mp.powmod(base, rough, q)
            if pow(image, 4, q) == q-1:
                passes += 1
                beta2 = pow(image, pow(rough, -1, A), q)
                matches = all(mp.powmod(p, (q-1)//A, q) == pow(beta2, j, q)
                              for p, j in zip(AXES, required, strict=True))
                if matches and fmpz(q).is_prime():
                    assert projected_row(q, base, AXES, AXES) == (beta2, required)
                    assert beta2 != base % q and n % q and first != q
                    print("Shift, first, second bits, gap, high, low",
                          shift, first, q.bit_length(), candidate-n, n >> width, n % (1 << 16))
                    print("Target, rows, positions, probable, passes",
                          target, row, required, index, probable, passes)
                    return
        q += direction*step
    raise AssertionError("no compatible second prime within the control interval")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with ctx.workprec(160):
        bounds()
    examples = 0
    first = first_prime()
    for shift in range(16, 201):
        if fmpz((35 << shift)**4+1).is_prime():
            match(shift, first)
            examples += 1
            if examples == 2:
                break
    assert examples == 2
