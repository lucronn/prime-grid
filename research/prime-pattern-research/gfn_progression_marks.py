"""Bound sign-compatible exposure for every large shift-four sublist after 79 bits."""

from decimal import Decimal as D, ROUND_FLOOR, localcontext
from hashlib import sha256
from random import Random

from flint import fmpz
import gmpy2 as mp
import numpy as np

from gfn_progression_supply import census


PROPOSALS = 1_048_576
DRAWS = 32_768
POPULATION = 3_600_000
MINIMUM = 1_600_000
DEPTHS = (82, 83)
RISK = D("1e-9")
# Recheck the recorded sufficient statistics before using the small pricing replay.
OBSERVED = {82: (19_482, 1_810_544), 83: (25_898, 2_093_956)}


def positions():
    """Each accepted k has unconditional mass 1/(4k), also in the 82-bit subset."""
    rng = Random(20261224186)
    accepted = []
    for _ in range(PROPOSALS):
        base = 1 << rng.randrange(55, 59)
        k = rng.randrange(base, 2*base)
        if rng.randrange(k) < base and fmpz((k << 24)+1).is_prime():
            accepted.append(k)
    return np.asarray(accepted, dtype="<u8")


def kl_lower(hits):
    """First excluded grid point below the observed fraction, one tail per depth."""
    assert 0 < hits < PROPOSALS
    mean = D(hits)/PROPOSALS
    limit = -RISK.ln()+D("1e-30")

    def excluded(index):
        q = D(index)/1_000_000
        divergence = mean*(mean/q).ln()+(1-mean)*((1-mean)/(1-q)).ln()
        return PROPOSALS*divergence > limit

    outside, inside = 1, round(mean*1_000_000)
    assert excluded(outside) and not excluded(inside)
    while inside-outside > 1:
        mid = (outside+inside)//2
        if excluded(mid):
            outside = mid
        else:
            inside = mid
    return D(outside)/1_000_000


def packed(bits):
    return int.from_bytes(np.packbits(bits, bitorder="little"), "little")


def negatives(p, ks):
    """Use (p/q)=(q/p) since q=1 mod 4. The intermediate fits in 35 bits."""
    assert 3 < p <= 2017 and p % 2
    nonsquare = np.ones(p, dtype=np.uint8)
    roots = np.arange(1, (p+1)//2)
    nonsquare[roots**2 % p] = 0
    residues = (((ks % p) << 24)+1) % p
    assert np.all(residues)
    return packed(nonsquare[residues])


def match_counts(sample, ks):
    """XOR prime signs into the mismatch mask, then count both nested samples."""
    target = packed(ks & 1)
    masks = {b: packed(ks < 1 << (b-24)) for b in DEPTHS}
    sizes = {b: mask.bit_count() for b, mask in masks.items()}
    signs = {2: 0}  # q = 1 mod 8
    counts = {b: [] for b in DEPTHS}
    for i, d in enumerate(sample):
        mismatch = target
        for prime, power in fmpz(d).factor():
            if power % 2:
                p = int(prime)
                if p not in signs:
                    signs[p] = negatives(p, ks)
                mismatch ^= signs[p]
        # Independent whole-row and one-position checks on the original even D.
        checks = range(len(ks)) if i in (0, len(sample)-1) else (i % len(ks),)
        for j in checks:
            k = int(ks[j])
            hit = mp.jacobi(d, (k << 24)+1) == 1-2*(k & 1)
            assert hit == (((mismatch >> j) & 1) == 0)
        for b, mask in masks.items():
            counts[b].append(sizes[b]-(mismatch & mask).bit_count())
    print("Distinct prime signs including two", len(signs))
    return counts


def exposure(hits, numerator):
    """Lower harmonic mass and upper mean shortfall below half compatibility."""
    assert 0 <= numerator <= hits*DRAWS
    mass = 4*kl_lower(hits)
    observed = D(numerator)/(2*hits*DRAWS)
    # Jensen in the k draws. A new D changes the mean by at most .5/DRAWS,
    # while one new k can change the entire column and costs at most 1/hits.
    correction = (-RISK.ln()/2*(D(".25")/DRAWS+D(1)/hits)).sqrt()
    deficiency = observed+correction+D("1e-40")
    return mass, observed, correction, deficiency


def removal_bound(hits, numerator):
    mass, observed, correction, deficiency = exposure(hits, numerator)
    compatible = D(".5")-POPULATION*deficiency/MINIMUM
    assert 0 < compatible < 1
    # The convex survival curve exp(-mass*f) lies below its chord on [0,1].
    removed = compatible*(1-(-mass).exp())
    lower = removed.quantize(D("1e-12"), rounding=ROUND_FLOOR)
    print("Accepted, KL lower, mass, deficiency numerator", hits, mass/4, mass, numerator)
    print("Observed, correction, upper deficiency, minimum compatibility",
          *(round(x, 12) for x in (observed, correction, deficiency, compatible)))
    print("Removal lower, survival upper", lower, 1-lower)
    return lower


def clipped_bound(bits, jobs):
    """Use the chord up to f=1/2, then its constant extension, for this quota."""
    assert MINIMUM <= jobs <= POPULATION
    mass, _, _, deficiency = exposure(*OBSERVED[bits])
    clipped = D(".5")-POPULATION*deficiency/jobs
    assert 0 < clipped < D(".5")
    lower = 2*clipped*(1-(-mass/2).exp())
    return lower.quantize(D("1e-12"), rounding=ROUND_FLOOR)


def run():
    live = census()[:POPULATION]
    ranks = np.random.Generator(np.random.PCG64(20261224187))
    indices = ranks.integers(0, POPULATION, DRAWS, dtype="<u4")
    print("Rank SHA256", sha256(indices.tobytes()).hexdigest())
    sample = live[indices].tolist()
    del live
    ks = positions()
    assert (1 << 55) <= ks.min() <= ks.max() < (1 << 59)
    counts = match_counts(sample, ks)
    bounds = {}
    for b in DEPTHS:
        positions_at_depth = ks[ks < 1 << (b-24)]
        digest = sha256(np.asarray(counts[b], dtype="<u4").tobytes()).hexdigest()
        print("Bits, position and count SHA256", b, sha256(positions_at_depth.tobytes()).hexdigest(), digest)
        hits = len(positions_at_depth)
        assert len(counts[b]) == DRAWS and 0 <= min(counts[b]) <= max(counts[b]) <= hits
        numerator = sum(max(0, hits-2*c) for c in counts[b])
        assert (hits, numerator) == OBSERVED[b]
        bounds[b] = removal_bound(hits, numerator)
    print("Combined sampling risk", 2*len(DEPTHS)*RISK)
    return bounds


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all census and sign checks")
    with localcontext() as context:
        context.prec = 60
        run()
