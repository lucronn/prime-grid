"""Transfer the original labels to short offset lists and bound one-window coverage."""
from hashlib import sha256
from math import comb, gcd, isqrt, prod

import numpy as np
from flint import arb, ctx, fmpz

from grid_radial_common import WHEEL, scales
from grid_radial_common_budget import BANDWIDTH, WIDTH, YEAR
from grid_radial_common_density import BATCHES, CAP, LIMIT, N
from grid_radial_eisenstein import MASK_DIGEST, witness_field
from grid_radial_order_tree import BITS, LEAVES
from grid_radial_screen import RESIDUES, choose_rows
from grid_radial_walk import HALF, ROW_DIGEST
from grid_radial_walk_extend import PACKED
from grid_strip_holdout import small_primes


UPPER = BITS*LEAVES
LOWER = (BITS-1)*LEAVES
LENGTH = N-UPPER-1


def saved_ranges():
    """Check the smooth part removed by the principal character at every survivor."""
    assert sha256(RESIDUES.read_bytes()).hexdigest() == ROW_DIGEST
    rows = choose_rows()
    assert BATCHES == len(set(rows)) == 62
    raw = PACKED.read_bytes()
    assert sha256(raw).hexdigest() == MASK_DIGEST
    words = np.frombuffer(raw, dtype="<u8")
    values = np.array(scales(), dtype="<u8")
    assert len(words) == len(values) == WIDTH and int(words.max()) < 2**BATCHES
    assert WHEEL.bit_length() == 96 and CAP == 2**35
    assert N % 2 == 0 and (N+44)//2 < N
    assert int(np.bitwise_count(words).sum()) == 9_975_704
    for p in small_primes(LIMIT):
        coefficients = [int(u % p) for u in rows]
        bad = np.array([sum(1 << i for i, u in enumerate(coefficients) if (1+u*a) % p == 0)
                        for a in range(p)], dtype="<u8")
        assert not np.any(words & bad[values % p])
    spans = []
    for i in range(BATCHES):
        live = np.flatnonzero(words & (1 << i))
        left = WHEEL//int(values[live[-1]])
        right = WHEEL//int(values[live[0]])
        spans.append(right-left)
    assert np.count_nonzero(words) == 920_476
    assert sum(spans)+BATCHES == 1_495_486_969_092_994_978_769_522_232_073
    print("Original W, surviving scales, min/max row spans", WHEEL, np.count_nonzero(words),
          min(spans), max(spans))
    print("Total dense positions over 62 windows", sum(spans)+BATCHES)
    r = witness_field()
    assert r % 4 == 3 and r > LIMIT


def controls():
    """Form literal principal, signed and truncated Lambert series on a small grid."""
    q, wheel = 47, 120
    choices = [a for a in range(1, wheel+1) if wheel % a == 0]
    grid = [(2*q*k*wheel, wheel//a, 1+2*q*k*a)
            for k in range(5, 19) for a in choices if gcd(1+2*q*k*a, wheel) == 1]
    top = max(t+d for t, d, n in grid)
    cutoff = isqrt(max(n for t, d, n in grid))
    assert cutoff < min(n for t, d, n in grid)
    principal = [0]*(top+1)
    signed = [0]*(top+1)
    blocked = bytearray(top+1)
    for c in range(1, top+1):
        if gcd(c, wheel) != 1:
            continue
        sign = int(fmpz(c).jacobi(q))
        for m in range(c, top+1, c):
            principal[m] += 1
            signed[m] += sign
        if 2 <= c <= cutoff:
            blocked[c::c] = bytes([1])*(top//c)
    primes = marks = 0
    first_false = None
    for t, d, n in grid:
        m = t+d
        assert m == d*n and gcd(n, d) == 1
        factors = fmpz(n).factor()
        tau = prod(e+1 for p, e in factors)
        prime = bool(fmpz(n).is_prime())
        marked = tau % 4 == 2
        assert principal[m] == tau and (min(3, principal[m]) == 2) == prime
        assert (not blocked[m]) == prime
        assert signed[m] == signed[n] and (signed[m] % 4 == 2) == marked
        assert not prime or marked
        if marked and not prime and first_false is None:
            first_false = n, factors
        primes += prime
        marks += marked
    assert (len(grid), cutoff, primes, marks) == (170, 450, 72, 76) and first_false
    print("Toy positions, cutoff, primes, mod-four marks, first composite mark",
          len(grid), cutoff, primes, marks, first_false)


def divisor_bound(odd_only):
    """Uniform Rankin bound over every possible common multiple."""
    theta = arb(1)/4
    beta = arb(7)/100
    constant = 2*arb(CAP)**theta
    # Beyond 71 the local factor is at most one by the binomial theorem.
    assert 1 + arb(73)/72*arb(73)**(-theta) < arb(73)**beta
    for p in small_primes(71):
        if p == 2 and odd_only:
            continue
        weight = arb(1) if p == 2 else arb(p)/(p-1)
        subtotal = maximum = arb(1)
        for e in range(1, 36):
            subtotal += weight*arb(p)**(-theta*e)
            maximum = max(maximum, subtotal*arb(p)**(-beta*e))
        constant *= maximum
    return constant


def alignment():
    """Brun–Titchmarsh first moment for a fixed row before sampling its multiplier."""
    two = arb(2)
    assert UPPER == 110_948_864 and LENGTH == 221_243_945
    assert UPPER+HALF.bit_length()+1 < LENGTH
    assert 2*LEAVES/(two**(BITS-1)-1) < two**-492
    assert LEAVES*(two**(1-BITS)+two**(-LENGTH)) < two**-492
    unit_cost = (1+two**-492)/(1-two**-492)
    needed = LENGTH*two.log()/(4*unit_cost)
    assert needed > 38_338_654
    primes = list(small_primes(29))
    assert prod(primes) <= 2*CAP < prod(primes)*31
    max_weight = prod(arb(p)/(p-1) for p in primes)
    assert max_weight < arb("6.331229") and needed/max_weight > 6_055_483
    print("Required weight, maximum per scale, required scale count", needed, max_weight,
          (needed/max_weight).ceil())
    for odd_only, cap in ((False, 187114), (True, 55573)):
        constant = divisor_bound(odd_only)
        assert constant < cap
        log_multiple = (needed/constant).log()/(arb("0.07")*two.log())
        if odd_only:
            log_width = log_multiple-70 + arb(6_055_483).log()/two.log()
            assert log_multiple > arb("134.71") and log_width > 87
        else:
            log_width = log_multiple-35
            assert log_multiple > arb("109.69") and log_width > arb("74.69")
        print("Odd parts only, Rankin constant, log2 common multiple and width lower",
              odd_only, constant, log_multiple, log_width)
    years = two**arb("74.69")/(8*BANDWIDTH*YEAR)
    assert years > 377
    print("One bit per position, minimum years", years)


def separate_rows():
    """Simultaneously exclude alignment in any two rows on most walk starts."""
    two = arb(2)
    assert HALF.bit_length() == 94_026 and 3*LOWER > N+44
    assert N-LOWER+8 < 222_000_000
    minimum = LENGTH-35-UPPER
    assert minimum == 110_295_046
    primes = list(small_primes(65_536))
    assert len(primes) == 6542
    divisor_bits = len(primes)*arb(222_000_001).log()/two.log() + arb(222_000_000)/16
    assert divisor_bits < 14_100_000
    endpoint = two**(HALF.bit_length()-LENGTH)
    probability = BATCHES*comb(BATCHES, 2)*two**divisor_bits*(
        two**(HALF.bit_length()-minimum) + endpoint)
    assert probability < two**-96_000_000
    print("Minimum gcd bits, divisor log2 bound, cross-row risk log2 upper",
          minimum, divisor_bits, probability.log()/two.log())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    controls()
    alignment()
    separate_rows()
    saved_ranges()
