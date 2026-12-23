"""Check the precision of an additive interval test on the fixed and fresh rows."""
from hashlib import sha256
from math import ceil, prod

from flint import arb, ctx
import numpy as np

from grid_reciprocal_density import K_BITS, T as WIDTH, WINDOWS
from grid_reciprocal_proth import (
    AT_CUTOFF, B, CUTOFF, MASK, N, parameters, screen,
)


def divisors():
    """For exclusions choose the largest recorded witness for the upper bound."""
    primes, powers, center = parameters()
    keep, indices = screen(primes, powers, center)
    assert sha256(MASK.read_bytes()).hexdigest() == AT_CUTOFF
    present = indices <= B
    slots = indices[present]-1
    first = np.full(B, CUTOFF, dtype=np.uint32)
    last = np.zeros(B, dtype=np.uint32)
    np.minimum.at(first, slots, primes[present])
    np.maximum.at(last, slots, primes[present])
    assert np.array_equal(last == 0, keep)
    multi = (last > first)
    assert int(multi.sum()) == 7467
    i = 410758-1
    assert (int(first[i]), int(last[i])) == (59, 13948061)
    assert (center//(i+1)+1) % (59*13948061) == 0
    print("Overlapping exclusions, cross-hits through B", multi.sum(),
          (multi & (first <= B)).sum())
    positions = (np.flatnonzero(~keep)+1).tolist()
    return positions, first[~keep].tolist(), last[~keep].tolist()


def quadratic(positions, factors):
    """Bound sum (B/(d*r_d))². Replace the base 1/(4d²) only at exclusions."""
    assert CUTOFF == 2*B
    precision = 1 << 72
    delta = 0
    for d, r in zip(positions, factors, strict=True):
        delta += (precision*(CUTOFF**2-r**2))//(4*(d*r)**2)
    # Integral bounds for the omitted terms of zeta(2).
    main = arb.pi()**2/24
    lower = main - arb(1)/(4*B) + arb(delta)/precision
    upper = main - arb(1)/(4*(B+1)) + arb(delta+len(positions))/precision
    return lower, upper


def linear(factors):
    """Use distinct rough primes on survivors, with a short periodic majorant."""
    precision = 1 << 64
    known = arb(sum(precision//r + 1 for r in factors))/precision
    # Each interval of this length contains exactly φ(period) integers coprime
    # to these primes. Assign their mass to the left endpoint, earliest first.
    wheel = (2, 3, 5, 7, 11, 13, 17)
    period = prod(wheel)
    capacity = prod(p-1 for p in wheel)
    unknown = B - len(factors)
    rest = arb(0)
    for j in range(ceil(unknown/capacity)):
        count = min(capacity, unknown - j*capacity)
        rest += arb(count)/(2*B + j*period)
    print("Linear known and remaining upper", known, rest)
    return known+rest


def saved():
    positions, first, last = divisors()
    lo, hi = quadratic(positions, last)
    old_lo, old_hi = quadratic(positions, first)
    print("Quadratic first divisors", old_lo, old_hi)
    print("Quadratic last divisors", lo, hi)
    assert old_lo > arb("1.02692")
    assert arb("0.90709686335") < lo < hi < arb("0.90709686336")
    # T >= B*2^N. Chosen r <= 2B on exclusions or <= sqrt(n) otherwise.
    assert N > 256 and B == 2**23
    assert (2*B)**2 < 2**256
    # Sum r²/K² <= B(T+1)/K² <= 2 B² / K, K=T/B.
    leakage = hi + arb(2)*B**2/2**256
    # The linear remainder is at most B² sqrt(T+1)/T.
    linear_upper = linear(last) + arb(2)*B**2/2**128
    print("Fixed quadratic, linear bounds", leakage, linear_upper)
    assert leakage < arb("0.908") and linear_upper < arb("0.99")
    assert leakage+arb(1)/32 < arb(61)/64 < 1-arb(1)/32
    assert B**2 * arb.pi()**2/6 < 2**47


def fresh():
    # D=BX/width, A=1+qc, R=qWk. R + (A-1)d < 3BX on all rows.
    assert (B, WIDTH, WINDOWS) == (2**23, 11200, 512)
    assert K_BITS > 256 and N > 256 and WIDTH+2 < 2**256
    total = arb(WINDOWS)*9*WIDTH**2*arb.pi()**2/6
    # (r-1)^2 <= n <= 4BX. Use X>=2^256 even in the final correction.
    error = total/B**2 + arb(WINDOWS)*4*WIDTH**3/(B*2**256)
    print("Fresh quadratic upper, no hits and unrestricted", error, total)
    assert error < arb("0.014") and total < 2**40
    # Address-weighted linear score with a different R per row.
    main = arb(WINDOWS)*WIDTH/B
    # For every d, (A-1)d/R <= width/K. Sum the offset and d*sqrt(n)/R.
    extras = arb(WINDOWS)*WIDTH**2 * (arb(1)/2**256 + arb(2)/2**128)
    print("Fresh linear count leakage", main + extras)
    assert main+extras < arb("0.684")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for verification")
    ctx.threads = 1
    ctx.prec = 160
    fresh()
    saved()
