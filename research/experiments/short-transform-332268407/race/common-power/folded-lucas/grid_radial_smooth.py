"""Compact reciprocal windows with a byte-valued Jacobi test."""
from math import gcd, prod

import numpy as np
from flint import arb, ctx

from grid_radial_common_density import N
from grid_radial_multinomial_oscillation import UPPER
from grid_radial_order_tree import BITS, HEIGHT, LEAVES
from grid_radial_seed_bounds import step_distribution
from grid_radial_smooth_pnt import MAX_BITS, MAX_SMALL_CONDUCTOR, estimates
from grid_radial_walk_bounds import spectrum
from grid_strip_holdout import small_primes

ROWS = (28, 28, 27, 29, 31, 29, 29, 29)
WIDTH = 1 << 22
CUTOFF = 1 << 20
EXTRA = 503
PRIMES = tuple(small_primes(20_000))
MIN_BITS = N + 24 - UPPER - MAX_BITS
TWO = arb(2)


def wheel(side):
    """W includes the allowed prime powers of b and an extra copy of small primes."""
    if not 0 <= side < len(ROWS):
        raise ValueError("Unknown wheel")
    value = 4
    powers = []
    for p in PRIMES[:10] + PRIMES[10+side::len(ROWS)]:
        power = p
        while power*p <= 6000:
            power *= p
        new = value*power*(p if p <= EXTRA else 1)
        if new.bit_length() > MAX_BITS:
            break
        value = new
        powers.append((p, power))
    else:
        raise AssertionError("Prime table needs extending")
    value <<= MAX_BITS-value.bit_length()
    assert value.bit_length() == MAX_BITS
    assert value % (4*prod(t for _, t in powers)) == 0
    assert all(p <= EXTRA or p == power for p, power in powers)
    return value, powers


def offsets(powers):
    """Generate b in sorted order and the bit loss v_2(sigma(odd part of b))."""
    values = np.ones(1, dtype=np.uint32)
    losses = np.zeros(1, dtype=np.uint8)
    for p, top in reversed(powers):
        parts = [values]
        tags = [losses]
        power, exponent = p, 1
        while power <= top:
            weight = 0
            if p != 2 and exponent % 2:
                t = (p+1)*(exponent+1)
                weight = (t & -t).bit_length()-2
            take = (values <= WIDTH//power) & (losses+weight <= 6)
            parts.append(values[take]*power)
            tags.append(losses[take]+weight)
            power *= p
            exponent += 1
        values = np.concatenate(parts)
        losses = np.concatenate(tags)
    order = values.argsort()
    values = values[order]
    assert np.all(values[1:] > values[:-1])
    return values, losses[order]


def marked(byte, loss):
    """The supplied byte is the positive-index coefficient of (theta^4-1)/8."""
    return int(byte) % (4 << int(loss)) == 2 << int(loss)


def conductor_mean():
    """Combine both parts of a primitive conductor before using the large sieve."""
    alpha, cut = arb("0.85"), arb("0.11")
    # d in [D,2D) from q, e in [E,2E) from W, so de < 4DE.
    # The larger of the two dyadic starting points is 2DE.
    top = UPPER + MAX_BITS + 1
    assert 100*top < 35*HEIGHT and 2+arb(4).log()+HEIGHT*TWO.log() < TWO**28
    terms = (3*top-alpha*UPPER+(2*cut-1)*HEIGHT,
             -alpha*(BITS-1),
             top-alpha*UPPER-cut*HEIGHT/2,
             2*top-alpha*UPPER-HEIGHT/2)
    assert UPPER < 2**27 and MAX_BITS+1 < 2**12
    boxes = TWO**(27+12+1)
    average = TWO**(12+6*28)*boxes*sum(TWO**t for t in terms)
    average += TWO**(top+28-HEIGHT)
    assert average < TWO**-214
    print("Conductor exponents and log2 mean error", terms, average.log()/TWO.log())
    return average


def discrepancy():
    average = conductor_mean()
    loss = len(ROWS)*average*TWO**100
    assert loss < TWO**-111
    print("Log2 step loss", loss.log()/TWO.log())
    return loss


def pair_correction(value):
    """Only primes outside W dividing an offset difference need charging."""
    product = 1
    factor = arb(1)
    for p in PRIMES:
        if value % p:
            product *= p
            if product >= WIDTH:
                return factor
            factor *= arb(p)/(p-1)
    raise AssertionError("Insufficient prime table")


def confirmation(live):
    """Fixed-list risk from two post-selection 64-bit prime fields."""
    # The scale 8*b*epsilon(b)*sigma(b_odd) is invertible in either field.
    assert 24*WIDTH**2*(1+arb(WIDTH).log()) < TWO**63
    bad_primes = (HEIGHT+27)//63
    pool = arb("0.99")*TWO**63/(64*TWO.log())
    risk = live*(bad_primes/pool)**2
    assert bad_primes == 5_272_902 and risk < arb("5.147e-15")
    print("Saved grid two-field false-match upper", risk)


def experiment():
    estimates()
    bad = step_distribution(arb("0.85")) + discrepancy()
    rate = spectrum()
    assert rate < TWO**-30 and N+24-511*LEAVES-MAX_BITS < 222_000_000
    assert 3*511*LEAVES > HEIGHT and HEIGHT == N+44 and MIN_BITS == 221_240_446
    assert 2*LEAVES/(TWO**511-1) < TWO**-492
    assert EXTRA**3 > WIDTH and 2**22 == WIDTH
    assert 8*prod(PRIMES[1:10]) == MAX_SMALL_CONDUCTOR
    assert 2*TWO**(44-100)+4*TWO**-143 < TWO**-54
    exponent = arb("0.49999")
    log_z = exponent*MIN_BITS*TWO.log()
    v = HEIGHT*TWO.log()
    rounding = WIDTH**2*(1+v)**2*TWO**((2*exponent-1)*MIN_BITS)
    assert rounding < TWO**-4300
    ratio = arb(1)
    for p in small_primes(CUTOFF):
        ratio *= arb(p)/(p-1)
    previous = []
    misses = []
    total = 0
    survivors = arb(0)
    noise = arb(0)
    for side, rows in enumerate(ROWS):
        value, powers = wheel(side)
        outside = prod(p for p, _ in powers if p > 29)
        assert all(gcd(outside, old) == 1 for old in previous)
        previous.append(outside)
        b, loss = offsets(powers)
        checksum = int((b.astype(np.uint64)*(loss+1)).sum())
        count = len(b)
        total += rows*count
        density = arb(1)
        for p, _ in powers:
            density *= arb(p)/(p-1)
        marginal = density*(arb(EXTRA-1)/EXTRA)**2
        mean = count*marginal*(1-TWO**-54)/v
        pair = 2*count*(count-1)*density**2*pair_correction(value)
        pair *= (1+TWO**-492)**2/log_z**2
        hit = mean-(pair+rounding)/2
        assert 0 < hit < 1
        misses.append((1-(1-rate)*hit)**rows)
        # At most one partial period for screening and one for square divisibility.
        survivors += rows*count*density/ratio*(1+TWO**(1_510_928-MIN_BITS))
        small = 2*density*(1+TWO**-492)*(arb(1)/CUTOFF+TWO**(80-MIN_BITS))
        small /= (MIN_BITS-161)*TWO.log()
        large = TWO**-80+TWO**(HEIGHT//2-MIN_BITS)
        noise += rows*count*(small+large)
        print("Wheel, last prime, count, checksum, rows, marginal sum, hit bound",
              side, powers[-1][0], count, checksum, rows, mean.str(13), hit.str(13))
    probabilities = [1-prod(misses[:j]+misses[j+1:]) for j in range(len(ROWS))]
    lower = min(probabilities)
    proof_loss = LEAVES*TWO**-511
    success = lower-bad-noise-proof_loss
    assert total == 26_949_672 and survivors < 7_846_054
    assert noise < arb("0.000002410") and success > arb("0.50658676")
    print("Raw labels, windows, total MiB, expected survivors upper", total,
          sum(ROWS), sum(ROWS)*WIDTH//2**20, survivors)
    print("Hit lower per excluded wheel", [p.str(12) for p in probabilities])
    print("Presence lower, false mark upper, proof success lower",
          lower-bad, noise, success)
    confirmation(7_843_124)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 160
    ctx.threads = 1
    experiment()
