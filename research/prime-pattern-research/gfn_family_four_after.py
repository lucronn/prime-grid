"""Bound the chance of preserving a cheapest list after rearranging screened rows."""

from argparse import ArgumentParser
from bisect import bisect_right
from contextlib import redirect_stdout
from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction
from hashlib import sha256
from math import factorial
from pathlib import Path
from random import Random
from struct import pack

from flint import arb, ctx, fmpz
from gmpy2 import is_prime, jacobi, powmod
import numpy as np

from gfn_family_four_depth import windows_at
from gfn_family_four_forced import JOBS, price_order, primary, prune
from gfn_family_four_twist import N, STEP, variance


BANDS = 45
START = 1 << 16
PREFIX = 3_047_424
TRIALS = 1 << 16
DRAWS = 1 << 18
SCALE = 1 << 64
STOP = windows_at(1350) << 22


def poisson_thresholds():
    """CDF ceilings at multiples of 2^-64, checked against a rational partial sum."""
    term = (-Decimal(BANDS)).exp()
    total = Decimal(0)
    partial = Fraction()
    thresholds = []
    for k in range(160):
        total += term
        partial += Fraction(BANDS**k, factorial(k))
        exact = arb(partial.numerator)/partial.denominator * arb(-BANDS).exp()
        end = int((total*SCALE).to_integral_value(rounding=ROUND_CEILING))
        assert end-1 < exact*SCALE < end <= SCALE
        thresholds.append(end)
        term *= Decimal(BANDS)/(k+1)
    assert thresholds == sorted(thresholds) and thresholds[-1] == SCALE
    return thresholds


def proposal(rng):
    """Each eligible prime q = 1 + STEP*t has unconditional mass 1/(45*t)."""
    base = START << rng.randrange(BANDS)
    t = rng.randrange(base, 2*base)
    if t >= STOP or rng.randrange(t) >= base:
        return None
    q = STEP*t+1
    if not is_prime(q):
        return None
    # The upper survival bound requires proven primes at the accepted positions.
    assert fmpz(q).is_prime()
    sign = int(powmod(2, (q-1)//4, q))
    assert sign in (1, q-1)
    wanted = (1 if sign == 1 else -1) * (-1 if t & 1 else 1)
    return q, wanted


def check_sign(z, q, wanted):
    t = (q-1)//STEP
    direct = powmod(4*z**4, N*t, q)
    assert direct in (1, q-1)
    match = jacobi(z, q) == wanted
    assert match == (direct == (-1)**t % q)
    return match


def sample_prefix(values, seed, thresholds):
    rng = Random(seed)
    digest = sha256()
    trials = primes = clear = 0
    for _ in range(TRIALS):
        z = int(values[rng.randrange(PREFIX)])
        count = bisect_right(thresholds, rng.getrandbits(64))
        trials += count
        hits = 0
        for _ in range(count):
            draw = proposal(rng)
            if draw is not None:
                primes += 1
                hits += check_sign(z, *draw)
        clear += hits == 0
        digest.update(pack("<QBB", z, count, hits))
    print("Seed, proposals, primes, zero hits, digest", seed, trials, primes, clear, digest.hexdigest())
    return clear


def upward(value, scale=10**12):
    return int((scale*value).ceil().unique_fmpz())


def shortage_test(clear, n, v):
    mean = arb(clear)/n + (arb(36)/(2*n)).sqrt()
    gap = JOBS+1-PREFIX*mean
    assert gap > 0
    upper = v*PREFIX/(v*PREFIX+gap**2)
    print("Trials, survival upper ppt, mean upper, prefix excess upper ppt",
          n, upward(mean), upward(PREFIX*mean, 1), upward(upper))
    return upper


def prefix(path):
    live = prune.load(path, "<u8", prune.REFERENCE[40][2])
    with redirect_stdout(None):
        axes = prune.even.axes()
        order = price_order(live)
        classes, *_ = prune.even.census(live, depth=40)
        rows = primary.full_prices(classes, primary.reductions())
    assert sha256(order).hexdigest() == "ae1834d7bcc8e4101c18841e2f77bd9535d5763319545fd333534c5317bead8c"
    assert sum(n for _, _, n in rows[:199]) == PREFIX and rows[198][0] < rows[199][0]
    values = np.sort(live[order[:PREFIX]])
    x, y = (np.array(list(axis), dtype="<u8") for axis in axes)
    table = prune.addresses(x, y, values)
    counts = np.bincount(table.ravel(), minlength=PREFIX+1)
    assert counts[:PREFIX].min() == 1
    counts[-1] = 0
    return values, axes, counts[table] == 1


def witnesses(axes, unique):
    """Use pivots with coefficient one and zeros in all earlier rows of a minor."""
    left, right = axes
    primes = sorted({p for axis in axes for row in axis.values() for p in row if p != 2})
    assert len(primes) == 81
    bits = {p: 1 << i for i, p in enumerate(primes)}

    def support(factors):
        return sum(bits[p] for p in set(factors) if p != 2)

    y = list(right)
    all_bits = [support(factors) for factors in right.values()]
    once = [support([p for p in factors if factors.count(p) == 1]) for factors in right.values()]

    def extend(indices, seen):
        basis = []
        for j in indices:
            free = once[j] & ~seen
            if free:
                p = primes[(free & -free).bit_length()-1]
                basis.append((j, p))
                seen |= all_bits[j]
        return basis

    digest = sha256()
    choices = []
    for x, row in zip(left, unique, strict=True):
        indices = np.flatnonzero(row).tolist()
        seen = support(left[x])
        basis = max((extend(indices, seen), extend(reversed(indices), seen)), key=len)
        assert basis
        previous = []
        for j, p in basis:
            z = x*y[j]
            assert z % p == 0 and z % (p*p) and all(w % p for w in previous)
            previous.append(z)
            digest.update(pack("<QQH", x, y[j], p))
        choices.append([j for j, _ in basis])
    lengths = sorted(map(len, choices))
    print("Row proof lengths, total, digest", lengths[:10], lengths[len(lengths)//2],
          lengths[-1], sum(lengths), digest.hexdigest())
    return primes, choices


def row_counts(axes, primes, choices):
    """Bit i records the sign at proposal i among accepted primes, including repeats."""
    rng = Random(20261224413)
    draws = [draw for _ in range(DRAWS) if (draw := proposal(rng)) is not None]
    print("Shared harmonic proposals and proven primes", DRAWS, len(draws))
    wanted = sum(1 << i for i, (_, sign) in enumerate(draws) if sign == 1)
    masks = {p: sum(1 << i for i, (q, _) in enumerate(draws) if jacobi(p, q) < 0)
             for p in primes}
    masks[2] = 0

    def signs(factors):
        result = 0
        for p in factors:
            result ^= masks[p]
        return result

    left, right = axes
    y = list(right)
    columns = [signs(factors) for factors in right.values()]
    digest = sha256()
    counts = []
    for i, (x, selected) in enumerate(zip(left, choices, strict=True)):
        base = wanted ^ signs(left[x])
        hits = 0
        for j in selected:
            word = base ^ columns[j]
            hits += word.bit_count()
            k = (i*len(right)+j) % len(draws)
            assert (word >> k) & 1 == check_sign(x*y[j], *draws[k])
        counts.append((hits, len(selected)))
        digest.update(pack("<II", hits, len(selected)))
    print("Row exposure counts digest", digest.hexdigest())
    return counts


def mean_upper(hits, length):
    """Invert the multiplicative lower-tail inequality for [0,1] observations."""
    h = arb(hits)/length
    assert h > 0

    def penalty(u):
        return u-h-h*(arb(u)/h).log()

    low, high = hits//length+1, DRAWS
    while high-low > 1:
        mid = (high+low)//2
        if penalty(mid) < 40:
            low = mid
        else:
            high = mid
    assert penalty(low) < 40 < penalty(high)
    return high


def row_limits(counts, excess):
    unit = arb(BANDS*START)/(DRAWS*(START-1))
    miss = []
    for hits, length in counts:
        upper = mean_upper(hits, length)
        average = (-unit*upper).exp()
        miss.append(upward((1-average)**length, 10**18))
    miss.sort(reverse=True)
    total = sum(miss)
    print("Largest ten row miss bounds, units of 10^-18", miss[:10])
    for omitted in (1, 3, 19, 227):
        discarded = 0
        best, skip = Fraction(total, omitted), 0
        for i in range(1, omitted):
            discarded += miss[i-1]
            bound = Fraction(total-discarded, omitted-i)
            if bound < best:
                best, skip = bound, i
        chance = arb(best.numerator)/(best.denominator*10**18)
        print("Removed rows, skipped, row bound ppt, combined ppt",
              omitted, skip, upward(chance), upward(chance+excess))


def main(path):
    assert STEP == 1 << 24 and START << BANDS == 1 << 61
    assert (STOP << 24)**16 >= 1 << 1350 and ((STOP-(1 << 22)) << 24)**16 < 1 << 1350
    print("Exclusive t cutoff", STOP)
    values, axes, unique = prefix(path)
    with redirect_stdout(None):
        rate = variance(max_twos=6, start=START)
    assert rate < Fraction("0.874092629")
    v = arb(874092629)/10**9
    thresholds = poisson_thresholds()
    total = 0
    for seed in (20261224411, 20261224412):
        clear = sample_prefix(values, seed, thresholds)
        shortage_test(clear, TRIALS, v)
        total += clear
    excess = shortage_test(total, 2*TRIALS, v)
    primes, choices = witnesses(axes, unique)
    counts = row_counts(axes, primes, choices)
    row_limits(counts, excess)
    assert 3*arb(-36).exp()+len(choices)*arb(-40).exp() < arb("1.3e-14")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    with ctx.workprec(384), localcontext(prec=110):
        main(parser.parse_args().live)
