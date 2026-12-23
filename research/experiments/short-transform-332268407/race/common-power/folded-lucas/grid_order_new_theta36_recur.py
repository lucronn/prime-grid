"""Periodic approximations to the weighted circle read. One-thread reduced controls."""
from collections import Counter, defaultdict
from math import isqrt, lcm
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly

from grid_affine_depth import mertens
from grid_order_new_theta36_circle import LENGTH, ORDER
from grid_order_new_theta36_line import BITS, K_BITS, LEAVES, N, TWO, W, coefficients, raw_rates
from grid_parallel_sqjointcmread import euler
from grid_strip_holdout import small_primes


CELL_BITS = 220_000_000
LONG_BITS = 1_243_800
EULER_BITS = 166_096_422


def bounds():
    _, high, second, original_false, loss = raw_rates()
    # Same moment estimates and shifted-prime allowance as the circle construction.
    assert 2*LENGTH < ORDER and ORDER % 3
    assert K_BITS-CELL_BITS-LONG_BITS == 120
    assert BITS*LEAVES+(4*W).bit_length() < N and (4*LENGTH).bit_length() < LONG_BITS
    # Outside the small-prime product, at most N/28 prime factors each cost 2^-28.
    ratio = mertens(28)[1]*(arb(N)/(28*2**28)).exp()
    ceiling = 2*ratio/(LONG_BITS*TWO.log())+TWO**-120
    mean = LENGTH*high/(1+TWO**-58)*(1-TWO**-59)*N/(N+28)
    excess = LENGTH**2*second/2
    false = original_false*(1+TWO**-20)+TWO**-47+TWO**(166_096_419-K_BITS)
    clean = mean-excess-LENGTH*false
    assert TWO.sqrt()*(mean-excess) > mean
    both = 2*mean-mean**2-2*excess+2*excess**2-2*LENGTH*false
    # Varying B leaves position zero on each line fixed.
    error = clean-ceiling-high-loss
    joint_error = both-ceiling-2*high-loss
    assert ceiling+2*high+loss < arb("0.00008388")
    assert error > arb("0.39978") and joint_error > arb("0.52801")
    print("Ratio, prime ceiling, clean single, clean pair, word and joint error floors",
          *(v.str(13) for v in (ratio, ceiling, clean, both, error, joint_error)))


def orders():
    assert 4*LENGTH+1 < 2**27
    assert 2*EULER_BITS >= N+27+4
    budget = CELL_BITS-27
    print("Binary and degree-52 field recurrence caps, sparse Euler caps",
          budget, budget//52, budget-EULER_BITS, (budget-EULER_BITS)//52)
    # Every 1+t^j divides 1+t^lcm(1,...,Y). Repetition costs only log2 bits.
    cutoff = 1 << 25
    prime_bits = sum(p.bit_length() for p in small_primes(cutoff))
    lcm_bits = prime_bits+25*isqrt(cutoff)
    assert prime_bits == 49_323_717 and 3*cutoff <= 2**27
    assert lcm_bits+27 == 49_468_544
    assert lcm_bits+27+EULER_BITS < budget
    print("Exact Euler numerator, truncated denominator degree, log2 period bound",
          3*cutoff*(cutoff+1)//2, lcm_bits+27)
    # A still larger cutoff when no exact sparse factor is retained.
    y = arb(152_000_000)
    log_lcm = y*(1+arb("0.05")/y.log()**2)+y.sqrt()*y.log()
    assert y > 122_568_683 and 3*y < 2**29
    assert log_lcm/TWO.log()+29 < budget
    print("Denominator alone, cutoff and log2 period bound", y, (log_lcm/TWO.log()+29).str(15))


def denominator(y):
    """Bit packing over F2 for the product through y, each factor cubed."""
    bits = 1
    for j in range(1, y+1):
        bits ^= bits << j
        bits ^= bits << (2*j)
    return nmod_poly([(bits >> j) & 1 for j in range(bits.bit_length())], 2)


def controls():
    length = 1 << 16
    exact, marked = coefficients(length)
    q, x, width = 127, 1 << 17, 4
    k = (x+24*q-1)//(24*q)
    assert k == 44 and 2*width < 52
    numerator = euler(16, length, 2)
    # Verify the full denominator identity by forming E^3 independently.
    e = euler(1, length, 2)
    cube = e.mul_low(e, length).mul_low(e, length)
    assert exact.mul_low(cube, length) == numerator
    samples = []
    for b in range(2*k, 3*k):
        for a in range(k, 2*k):
            start = (q-1)//2+q*a
            indices = [start+i*q*b for i in range(width)]
            assert start < q*b and indices[-1] < length
            labels = [24*j+13 for j in indices]
            assert x < labels[0] and labels[-1] < q**3
            # For four weights the powers are distinct polynomial-basis bits.
            word = sum(marked[j] << i for i, j in enumerate(indices))
            clean = 1 <= word.bit_count() <= 2 and all(
                bool(fmpz(n).is_prime()) == bool(marked[j])
                for n, j in zip(labels, indices, strict=True))
            samples.append((a, b, indices, word, clean))
    print("Reduced lines, clean one/two, nonzero", len(samples),
          sum(s[4] for s in samples), sum(bool(s[3]) for s in samples))
    for y in (1, 2, 4, 8, 16, 32, 64):
        den = denominator(y)
        inv = den.inverse_series_trunc(length)
        approx = numerator.mul_low(inv, length)
        # Verify the quotient period by a second route using one full cycle.
        period = lcm(*range(1, y+1)) << (3*y-1).bit_length()
        if period < length:
            template = (nmod_poly([1]+[0]*(period-1)+[1], 2))//den
            assert template*den == nmod_poly([1]+[0]*(period-1)+[1], 2)
            assert all(inv[j] == template[j % period] for j in range(length))
        correct = useful = 0
        for _, _, indices, word, clean in samples:
            guess = sum(int(approx[j]) << i for i, j in enumerate(indices))
            correct += guess == word
            useful += guess == word and clean
        print("Cutoff, degree, correct whole words, correct clean words", y, den.degree(), correct, useful)
    # Find the exact modal word in each class. A lookup may see the held variable.
    for period in (1, 2, 4, 8, 16):
        maxima = []
        for varying in (0, 1):
            cells = defaultdict(Counter)
            for a, b, _, word, _ in samples:
                fixed, variable = (b, a) if varying == 0 else (a, b)
                cells[fixed, variable % period][word] += 1
            maxima.append(sum(max(hist.values()) for hist in cells.values()))
        print("Period, optimal agreements with A or B restricted", period, *maxima)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    bounds()
    orders()
    controls()
    print("CPU seconds", round(process_time()-started, 3))
