"""Can any pattern in the affine exclusion mask rank a single candidate?"""
from math import gcd
from flint import arb, ctx, fmpz
import numpy as np

from grid_reciprocal_flat import MIN_W, T, moments
from grid_twin_rectangles import SHIFT


def small_control():
    """Fix all mask roots. Vary only the unit step, checking each row separately."""
    q = 29*31
    w = 2*3*5*7*11
    units = np.array([a for a in range(w) if gcd(a, w) == 1])
    accepted = np.array([t for t in range(w) if gcd(t-SHIFT, w) == 1])
    starts = (-pow(q, -1, w)+units[:, None]*(accepted-SHIFT)) % w
    legal = np.array([c for c in range(w) if gcd(1+q*c, w) == 1])
    assert starts.shape == (480, 480)
    assert np.all(np.sort(starts, axis=0) == legal[:, None])
    assert np.all(np.sort(starts, axis=1) == legal)
    for d in range(1, 5):
        prime = np.array([bool(fmpz(1+q*(c+w*d)).is_prime()) for c in range(w)])
        assert not np.any(prime[np.gcd(1+q*np.arange(w), w) != 1])
        hits_by_offset = prime[starts].sum(axis=0)
        assert np.all(hits_by_offset == prime.sum())
        print("Column, minimum / maximum prime hits over 480 slopes at any admitted t",
              d, hits_by_offset.min(), hits_by_offset.max())


def bounds():
    """Price selection using only the mask, or the mask and slopes through 947."""
    _, upper, _ = moments()
    two = arb(2)
    per_address = upper/T
    minimum = 3_429_033
    assert per_address < arb("1.458138e-7")
    assert (minimum-1)*per_address + two**-38 < arb("0.5")
    print("Good-q per-address upper, necessary tests for 50 percent on fresh draws",
          per_address, minimum)

    # Brun–Titchmarsh on a progression modulo q * product of disclosed primes.
    bits = fmpz.primorial_ui(947).bit_length()
    assert bits < 1400
    bound = 2*arb("33.57485475")*(1+two**-492)/((MIN_W-bits)*two.log())
    assert bound < arb("4.37875e-7") and bound*1_141_878 < arb("0.5")
    print("Disclosed bits upper, per-address upper with small slopes, any valid q", bits, bound)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 144
    small_control()
    bounds()
