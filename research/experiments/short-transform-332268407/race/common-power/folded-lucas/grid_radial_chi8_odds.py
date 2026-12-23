"""Numerical bounds for the grouped 55- and 62-row fresh experiments."""
from fractions import Fraction

import numpy as np
from flint import arb, ctx

from grid_radial_chi8 import LARGE, POWERS, code, split_scales
from grid_radial_chi8_screen import CUTOFF, PRIMORIAL
from grid_radial_common import scales
from grid_radial_common_budget import WIDTH
from grid_radial_common_density import CAP, N
from grid_radial_multinomial_oscillation import UPPER, finite_sums
from grid_radial_order_tree import HEIGHT, LEAVES
from grid_radial_seed_bounds import discrepancy, step_distribution
from grid_radial_theta_bounds import DET_BITS, L_BITS
from grid_radial_walk_bounds import spectrum
from grid_strip_holdout import small_primes

TWO = arb(2)


def uniformity():
    """Replacing the one forbidden nonzero value by zero gives each unit once."""
    count = 0
    for g in LARGE:
        for scalar in range(1, g):
            result = []
            for primary in range(1, g):
                residue = (1+scalar*primary) % g
                result.append(residue or 1)
            assert sorted(result) == list(range(1, g))
            count += len(result)
        for power in POWERS:
            units = list(range(2, 4*power, 4))
            assert sorted(g*u % (4*power) for u in units) == units
    print("Reduced-class checks", count)
    keys = {code(power, g) for power in POWERS for g in (1, *LARGE)}
    assert len(keys) == 112 and 0 < min(keys) < max(keys) < 512
    # The original sieve flags are equivalent on the branch selected for each h.
    assert CUTOFF > 512 and PRIMORIAL.bit_length() == 1_510_927
    # In units of k, the common left trim is 4P(1+lambda_max z).
    shift_bits = 2+PRIMORIAL.bit_length()+9+64
    assert L_BITS == N-UPPER+3 and shift_bits+100_000_000 < L_BITS
    assert 2*UPPER+94_027 < N-100 and UPPER+shift_bits+2*35+5 < DET_BITS
    assert CAP == 2**35 and 3*511*LEAVES > HEIGHT == N+44


def total_loss():
    values = np.array(scales(), dtype=np.int64)
    power, g, h = split_scales(values)
    assert int(h.max()) == 1_094_496_975
    assert np.all(4*h <= CAP) and np.all(power*g*h == values)
    # 4h divides W by construction. The discrepancy estimate at 2*(4h)
    # is included in the earlier union over all scales.
    upper = TWO**36
    assert (N-1)*TWO.log() > arb("0.03")*upper.sqrt()*upper.log()**3
    loss = Fraction(0)
    for p in (1, *LARGE):
        piece = h[g == p]
        loss += Fraction(8*p*int(piece.sum()), max(p-1, 1))
    assert loss == Fraction(860510509944945395453, 2731365)
    print("Sum of marginal error weights", loss)
    return arb(loss.numerator)/loss.denominator


def estimates():
    uniformity()
    loss = total_loss()
    single, pairs, _ = finite_sums()
    bad = step_distribution(arb("0.85"))+discrepancy(arb("0.85"))
    rate = spectrum()
    w, v = (N-1)*TWO.log(), HEIGHT*TWO.log()
    assert 2*TWO**(44-100)/254 < TWO**-60
    # Guaranteed common interval after trimming both possible offsets.
    mu = (single*(1-TWO**-60)-arb("1.01")*loss/(160*w))*(1-TWO**-100_000_000)/v
    collision = (arb(1)/CUTOFF).exp()*(1+(1+DET_BITS*TWO.log())/TWO**64)
    exponent = arb("0.49999")
    log_z = exponent*L_BITS*TWO.log()
    rounding = WIDTH**2*(1+v)**2*TWO**((2*exponent-1)*L_BITS)
    assert rounding < TWO**-4300
    same = 2*pairs*collision*(1+TWO**-492)**2/log_z**2+rounding
    hit = mu-same/2
    print("One-row mean lower, ordered pairs upper, hit lower", mu, same, hit)
    assert mu > arb("0.01554174") and same < arb("0.00574915")
    assert hit > arb("0.01266716")
    ratio = arb(1)
    for p in small_primes(CUTOFF):
        ratio *= arb(p)/(p-1)
    # Count the explicit paired-divisor scan even for the smallest label.
    # Discard an incomplete period of 2Pq, then d = +/-1 mod r.
    period_bits = 1+PRIMORIAL.bit_length()+UPPER
    assert period_bits == 112_459_792 and ratio < 25
    assert ratio*(1+TWO**-492) < 26 and N % 2 == 0
    limit = TWO**(N//2)
    retained = (limit-TWO**period_bits)/26-2*(limit/TWO**511+1)-1
    assert retained > TWO**166_096_400
    print("Sieve ratio, lower exponent of explicit terms per group", ratio, 166_096_400)
    base_loss = 2*LEAVES*TWO**-511+2*TWO**-N
    assert base_loss < TWO**-492
    for rows, target in ((55, "0.5039827"), (62, "0.5463281")):
        miss = (1-hit)*(1-(1-rate)*hit)**(rows-1)
        presence = (1-bad)*(1-miss)
        success = presence-TWO**-482-base_loss
        assert success > arb(target)
        # Marginal sieve density. Allow one extra incomplete period.
        mean = rows*single/ratio*(1+TWO**(PRIMORIAL.bit_length()-L_BITS))
        print("Rows, expected survivors upper, presence and proof lower",
              rows, mean, presence, success)
        trials = 7 if rows == 55 else 4
        parity = (presence-arb("9.015e-7"))*(1-TWO**-trials)-base_loss
        print("Parity masks and success lower", trials, parity)
        assert parity > arb("0.5")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    estimates()
