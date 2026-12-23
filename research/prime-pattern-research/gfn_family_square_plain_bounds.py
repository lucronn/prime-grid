"""Check ordinary outer splits and joins over all square-family field choices."""

from fractions import Fraction

from gfn_discovery_parity_check import K, LIMIT, R, output_limit
from gfn_discovery_parity_grid import PRIMES
from gfn_family_square_bounds import limits
from gfn_half_fold_check import encode, signed
from gfn_skip_middle_cut import root, times


def shifted_peak(q, magnitude):
    """The last plain arm is x - q * floor((x + K/2)/K)."""
    peak = covered = 0
    for j in range(-2, 3):
        low = max(-magnitude, j*K-K//2)
        high = min(magnitude, j*K+K//2-1)
        if low > high:
            continue
        covered += high-low+1
        # Within one bin the output has slope one. Both the shift and
        # rounded_high(x,4) are monotone, so checking both ends suffices.
        for x in (low, high):
            assert ((x >> 29)+1) >> 1 == (4*x+LIMIT)//R == j
            assert signed(x-j*q) == x-j*q
            peak = max(peak, abs(x-j*q))
    assert covered == 2*magnitude+1
    return peak


def check(q):
    h = q//2
    pad = max(q-K, 2*(K-q))
    # For any signed a, fold(a) is a - j*q with j = floor(a/K).
    for j in range(-2, 2):
        assert -pad <= j*(K-q) < j*(K-q)+K <= q+pad
    assert q+pad < LIMIT  # Both fold(a) and fold(a)-q fit.

    def weighted(m):
        # |R*w - q*round(R*w/q)| <= h and product rounding costs q/2.
        return (LIMIT*q+m*h)//R

    def restored(m):
        # A floor product lies in [-m*h/R,q+m*h/R]. Paired with
        # fold(a), both the difference and the sum minus q fit this cap.
        return q+pad+(m*h+R-1)//R

    # Depth zero is the original rounded split. Depth one now uses
    # the ordinary fold and floor product on the parent root.
    first = q+weighted(q)
    forward = [first, restored(first)]
    for depth in range(2, 17):
        m = forward[-1]
        forward.append(restored(m) if depth % 2 else m+weighted(m))
    assert max(forward) < LIMIT
    # Two wrapping products err by at most 1 + m/R word units in sum.
    # The same strict margin avoids a wrap past either centered endpoint.
    slack = Fraction(LIMIT, q)-1-Fraction(forward[-1], R)
    assert slack > 0

    # Reuse the existing centered octet, signed dot and terminal checks.
    # Their input bound q//2 follows from the fresh decoding margin.
    _, _, _, _, raw, terminal, inverse_peak, undo = limits(q, False)
    bias = max(pad, (q+3)//4)
    assert raw == terminal and terminal*h <= bias*R
    inverse = [q+2*bias]
    for _ in range(8):
        m = restored(inverse[-1])
        inverse.extend((m, m+weighted(m)))
    assert max(inverse) == inverse_peak < LIMIT
    plain = shifted_peak(q, inverse[-1])
    product = weighted(inverse[-1])
    assert product == undo
    assert max(plain, product) <= output_limit(q) < q

    # The shifted sum has the same residue as a weighted unit arm. Only
    # quotient four gives the identical formula for all signed words.
    unit, quotient = encode(1, q)
    assert unit == 1 and quotient in (4, 5)
    x = K//2-1
    assert x <= inverse[-1]
    shifted = x-q*((4*x+LIMIT)//R)
    exact = times(x, 1, q, True)
    assert shifted-exact == (quotient-4)*q
    return max(forward), forward[-1], slack, max(inverse), plain, product, quotient


def reject_raw_sum():
    """Dropping normalization entirely loses a residue on a legal first split."""
    q = max(PRIMES)
    eighth = root(q, 8)
    fourth = eighth*eighth % q
    assert (q, fourth, eighth) == (1_103_626_241, 833_481_473, 1_058_021_732)
    # Lane zero keeps x.r0 and x.r4 as y.r0 and y.r8 across exchange.
    r0, r8, r4, r12 = q-1, 39, 109, 0
    a = r0+times(r8, fourth, q, True)
    b = r4+times(r12, fourth, q, True)
    y = times(b, eighth, q, True)
    assert y == times(b, eighth, q, False)
    assert (a, b, y) == (1_604_242_698, 109, 547_239_724)
    raw = a+y
    assert raw == 2_151_482_422 > LIMIT and signed(raw) % q != raw % q
    folded = a-(a >> 30)*q
    for result, target in ((folded-q+y, raw), (folded-y, a-y)):
        assert signed(result) == result and result % q == target % q
    print("No-fold sum, wrapped word, true and wrapped residues", raw, signed(raw),
          raw % q, signed(raw) % q)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable range and damage checks")
    assert (K, LIMIT, R) == (1 << 30, 1 << 31, 1 << 32)
    assert len(PRIMES) == len(set(PRIMES)) == 64
    records = [check(q) for q in PRIMES]
    forward, prewrap, slack, inverse, plain, product, unit = zip(*records, strict=True)
    assert unit.count(5) == 36
    print("Fields, forward peak, prewrap, minimum slack", len(records), max(forward),
          max(prewrap), min(slack), float(min(slack)))
    print("Inverse peak, shifted sum, weighted difference", max(inverse), max(plain), max(product))
    print("Identical unit formulas, differing word witnesses", unit.count(4), unit.count(5))
    reject_raw_sum()
