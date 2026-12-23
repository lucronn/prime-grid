"""Nested harmonic supply checks for the original ascending shift-four prefixes."""

from decimal import Decimal as D, localcontext
from hashlib import sha256
from random import Random

from flint import fmpz
import gmpy2 as mp
import numpy as np

import gfn_shift_four as four


DEPTHS = range(79, 87)
BANDS = range(16, 62)
PROPOSALS = 1_048_576
KL_RISK = D("5e-11") / len(DEPTHS)
LOG_GATE = 28


def census():
    """Recheck both axes and the archived product, strike and survivor hashes."""
    left, _ = four.axis(237377, 247389)
    right, _ = four.axis(219468, 228725)
    assert four.grid.digest(left) == "c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067"
    assert four.grid.digest(right) == "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9"
    live = four.census(left, right)
    assert len(live) == 3_717_087 and np.all(live[1:] > live[:-1])
    four.covariance()
    return live


def positions():
    """Each prime position has proposal mass 1/(46k), including in each subrange."""
    rng = Random(20261224113)
    accepted = []
    for _ in range(PROPOSALS):
        base = 1 << rng.randrange(BANDS.start, BANDS.stop)
        k = rng.randrange(base, 2*base)
        if rng.randrange(k) < base and fmpz((k << 24)+1).is_prime():
            accepted.append(k)
    print("Position count and digest", len(accepted), four.grid.digest(accepted))
    return accepted


def kl_upper(hits):
    """First excluded grid point above the empirical fraction, one tail per depth."""
    assert 0 < hits < PROPOSALS
    mean = D(hits)/PROPOSALS
    limit = -KL_RISK.ln()+D("1e-30")

    def excluded(index):
        q = D(index)/1_000_000
        divergence = mean*(mean/q).ln()+(1-mean)*((1-mean)/(1-q)).ln()
        return PROPOSALS*divergence > limit

    inside, outside = round(mean*1_000_000), 999_999
    assert not excluded(inside) and excluded(outside)
    while outside-inside > 1:
        mid = (inside+outside)//2
        if excluded(mid):
            outside = mid
        else:
            inside = mid
    return D(outside)/1_000_000


def verify(live, accepted):
    """Use the same positions and rank draws for every nested depth."""
    assert four.PLAN.threshold == D(".521") and four.PLAN.alpha == D(".466")
    risk = len(DEPTHS)*(KL_RISK+len(four.PLAN.counts)*D(-LOG_GATE).exp())
    assert risk < D("1e-10")
    print("Simultaneous sampling risk", risk)
    bits = np.array([k.bit_length()+24 for k in accepted], dtype=np.uint8)
    assert 40 < bits.min() <= bits.max() <= DEPTHS[-1]
    ranks = np.random.Generator(np.random.PCG64(20261224114))
    checksum = sha256()
    moments = {b: [] for b in DEPTHS}
    for size in four.PLAN.counts:
        indices = ranks.integers(0, size, (len(accepted), 16), dtype="<u4")
        checksum.update(indices.tobytes())
        counts = []
        for k, row in zip(accepted, live[indices].tolist(), strict=True):
            q, sign = (k << 24)+1, 1-2*(k & 1)
            counts.append(sum(mp.jacobi(d, q) == sign for d in row))
        matches = np.asarray(counts, dtype=np.int64)
        for b in DEPTHS:
            c = matches[bits <= b]
            # x = (.521 - c/16)/2. Sum x-x² with exact denominator 16000².
            bound = int(((4168-500*c)*(11832+500*c)).sum())
            moments[b].append((bound, size, int(c.sum()), int(c @ c)))
    print("Prefix rank digest", checksum.hexdigest())
    print("Moment digest", sha256(repr(moments).encode()).hexdigest())

    passed = True
    print("Bits, hits, KL upper, survival lower, requested, minimum log lower, prefix")
    for b in DEPTHS:
        hits = int(np.count_nonzero(bits <= b))
        upper = kl_upper(hits)
        # All proposals, including later bands, enter each KL inversion.
        floor = (-four.PLAN.threshold*len(BANDS)*upper-D(1)/(2*65535)).exp()
        requested = four.PLAN.alpha*79/b
        bound, size, _, _ = min(moments[b])
        print(b, hits, upper, round(floor, 12), round(requested, 12), bound/16000**2, size)
        passed &= floor >= requested and bound >= LOG_GATE*16000**2
    assert passed, "one or more supply gates failed"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all inventory and sign checks")
    with localcontext() as context:
        context.prec = 60
        verify(census(), positions())
