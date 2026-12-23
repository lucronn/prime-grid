"""Bound nearby off-grid primes for the independent 620-row reciprocal search."""
from math import comb, factorial, gcd, lcm, log1p, prod, sin

from flint import arb, ctx, fmpz

from grid_circle_certified import verify
from grid_reciprocal_density import (
    B, K_BITS, N, PRIME_COUNT, SCREEN, T, UPPER, W_BITS,
    pair, parameters, single, wheel,
)
from grid_reciprocal_word import COUNT, FIELD, ROWS, encode


SHIFT_BITS = 200


def controls():
    """Check both neighbor constructions including the shift permutation."""
    factors = (10007, 10009)
    q = prod(factors)
    bound, width, x = 5, 4, 2**74
    w = 2*3*5*lcm(*range(1, width+1))
    start = (bound*x + q*w - 1)//(q*w)
    shifts = [c for c in range(w) if gcd(1+q*c, w) == 1]
    short = [j for j in range(1, 2*w) if gcd(1+q*j, w) == 1][:bound]
    full = [w*j for j in range(1, bound+1)]
    assert len(short) == len(full) == bound
    for j in short + full:
        mapped = {(c + j*(1+q*c)) % w for c in shifts}
        assert mapped == set(shifts)
    totals = [0, 0]
    beside_empty = [0, 0]
    rows = empty = 0
    weakest = 1.0
    for c in shifts:
        offset = 1+q*c
        for h in range(16):
            k = start + h*start//16
            labels = [offset + q*(w//d)*k for d in range(1, width+1)]
            target = labels[0]
            vacant = not any(fmpz(n).is_prime() for n in labels)
            rows += 1
            empty += vacant
            for i, steps in enumerate((short, full)):
                hits = 0
                for j in steps:
                    m = target + q*offset*j
                    carry, shift = divmod(c + offset*j, w)
                    assert 0 <= carry <= q*j
                    assert m == 1+q*shift+q*w*(k+carry)
                    assert target < m < q**3 and gcd(m, w) == 1
                    assert (m-1) % q == (m-q*w*k) % offset == 0
                    if i == 1:
                        assert (m-offset) % (q*w) == 0 and shift == c
                    if fmpz(m).is_prime():
                        assert any(verify(m, factors, b) for b in (2, 3, 5))
                        if vacant:
                            # Squared sinc with frequency cutoff start/(q*max(steps)).
                            u = start*log1p((m-target)/target)/(2*q*max(steps))
                            assert 0 < u < 0.5
                            weakest = min(weakest, (sin(u)/u)**2)
                        hits += 1
                totals[i] += hits
                beside_empty[i] += vacant and hits > 0
    assert (rows, empty, totals, beside_empty) == (1536, 1148, [530, 514], [340, 332])
    assert weakest > 0.91
    print("Minimum toy squared-sinc response beside an empty row", weakest)
    print("Toy rows, empty rows, nearby primes, empty rows beside a prime",
          rows, empty, totals, beside_empty)


def admissible(ratio):
    """Bonferroni lower bound uniform in the choice of q."""
    size = 2**SHIFT_BITS
    rounding = sum(comb(PRIME_COUNT, j) for j in range(1, 12))
    lower = 1/ratio - ratio.log()**12/factorial(12) - arb(rounding)/size
    assert lower > arb("0.03107") and size*lower > B
    assert B == 2**23 and SHIFT_BITS//23 == 8
    print("Admissible fraction lower, short step count retained", lower, B)


def screen_loss(ratio):
    """Cost of also requiring the original target to avoid all primes up to x."""
    two = arb(2)
    log_x = arb(SCREEN).log()
    mertens = arb.const_euler().exp()*log_x*(1+arb("0.2")/log_x**2)
    weight = (mertens/ratio).log() + 1/arb(B)
    assert SCREEN == 10**8 and B < SCREEN < 2**27
    assert K_BITS - 27 > 500
    # For p|n, k has at most ceil(K/p) choices in its progression.
    # The prime neighbor then has step p*q*W.
    loss = 2*ratio*(1+two**-492)*(1+two**-500)*weight/((K_BITS-28)*two.log())
    assert loss < arb("5.684e-8")
    return loss


def bounds():
    parameters()
    _, ratio = wheel()
    admissible(ratio)
    a, upper = single(ratio)
    b = pair(ratio)
    extra = screen_loss(ratio)
    two = arb(2)
    assert ROWS == 620 and COUNT == ROWS*T == 6_944_000
    mixed = [i for i in range(ROWS)
             if encode(i*T+1, FIELD)[0]*encode((i+1)*T, FIELD)[0] < 0]
    assert mixed == [310]
    rows = ROWS - len(mixed)
    # Conditional on q, any off-row equality with one fixed neighbor
    # has probability at most q/X by the point-mass bound.
    collision = 2*rows*B*COUNT*two**(UPPER-N)
    assert collision < two**-200_000_000
    failure = screened_failure = two**-38 + collision
    for full in (False, True):
        exponent = K_BITS-UPPER-(W_BITS+23 if full else SHIFT_BITS)
        assert exponent == (86_068_034 if full else 98_181_381)
        factor = arb(1) if full else (arb(SHIFT_BITS//23)/B).exp()
        pairs = B*(B-1)*b*factor
        print("Wheel enforced, log2 resolution exponent, pair upper", full, exponent, pairs)
        for screen in (False, True):
            mean = B*(a-two**(-exponent)-(extra if screen else 0))
            assert mean > 0
            hit = mean**2/(mean+pairs) - T*upper
            assert 0 < hit < 1
            miss = (1-hit)**rows
            if screen:
                screened_failure += miss
                assert hit > arb("0.01265637")
            else:
                failure += miss
                assert hit > arb("0.04589378")
            print("Additional screen, mean lower, beside empty lower, miss upper",
                  screen, mean, hit, miss)
    assert failure < arb("4.2e-12") and screened_failure < arb("0.000754")
    print("Either spacing fails, before and after extra screening", failure, screened_failure)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    controls()
    bounds()
