"""Estimate harmonic sign compatibility on every large subset of the fixed GFN list."""

from decimal import Decimal as D, localcontext
from hashlib import sha256
from math import prod
from random import Random

from flint import fmpz
import gmpy2 as mp
import numpy as np

from gfn_phase_transfer import HIST
from gfn_progression_marks import POPULATION, census, negatives, packed


PRIMES = (3, 5, 7, 11, 13, 17)
PERIOD = prod(PRIMES)
ALLOWED = prod(p-1 for p in PRIMES)
DRAWS = 1 << 20
ROWS = 1 << 16
RISK = D("1e-9")
DEPTHS = (79, 82, 83)
MIN_EARLY = 450_000
MIN_LATE = 1_600_000
OBSERVED = {
    79: (79360, 7431998, 7449500, 2549947988),
    82: (54043, 6154982, 6042558, 1764689080),
    83: (71719, 7064441, 6957103, 2352463704),
}


def wheel():
    residues = np.arange(PERIOD, dtype="<u8")
    valid = np.gcd((residues << 24)+1, PERIOD) == 1
    table = residues[valid].tolist()
    assert PERIOD == 255255 and len(table) == ALLOWED == 92160
    return table


def strata(early):
    # For each dyadic interval allow a full last wheel turn, rejecting its excess.
    bands = range(20, 55) if early else range(55, 59)
    turns = []
    for exponent in bands:
        start = 1 << exponent
        turns.append((start, (start+PERIOD-1)//PERIOD))
    factor = min(start//count for start, count in turns)
    assert all((count-1)*PERIOD < start <= count*PERIOD and count*factor <= start
               for start, count in turns)
    return turns, factor


def positions(early, table):
    rng = Random(20261225011 if early else 20261225012)
    turns, factor = strata(early)
    result = []
    for _ in range(DRAWS):
        start, count = rng.choice(turns)
        residue = rng.choice(table)
        k = start+(residue-start) % PERIOD+PERIOD*rng.randrange(count)
        if k < 2*start and rng.randrange(k) < factor*count and fmpz((k << 24)+1).is_prime():
            result.append(k)
    assert all(mp.is_prime((k << 24)+1) for k in result)
    ks = np.asarray(result, dtype="<u8")
    print("Early, factor, retained, LE u64 SHA256", early, factor, len(ks), sha256(ks).hexdigest())
    return ks


def sample(ks, rows, early):
    # Arrange the nested samples as contiguous bit strings. Preserve duplicates.
    if early:
        sizes = {79: len(ks)}
    else:
        lower = ks < (1 << 58)
        sizes = {82: int(lower.sum()), 83: len(ks)}
        ks = np.concatenate((ks[lower], ks[~lower]))
    masks = {b: (1 << m)-1 for b, m in sizes.items()}
    sums = {b: [0, 0, 0] for b in sizes}
    parity = packed(ks & 1)
    signs = {2: 0}
    previous = 0
    for row, d in enumerate(rows):
        mismatch = parity
        for prime, exponent in fmpz(d).factor():
            if exponent & 1:
                p = int(prime)
                if p not in signs:
                    signs[p] = negatives(p, ks)
                mismatch ^= signs[p]
        checks = range(len(ks)) if row == 0 else (row % len(ks),)
        for j in checks:
            k = int(ks[j])
            match = mp.jacobi(d, (k << 24)+1) == 1-2*(k & 1)
            assert bool((mismatch >> j) & 1) != match
        for b, m in sizes.items():
            bias = m-2*(mismatch & masks[b]).bit_count()
            sums[b][0] += max(0, -bias)
            sums[b][1] += max(0, bias)
            if row % 2:
                inner = m-2*((mismatch ^ previous) & masks[b]).bit_count()
                sums[b][2] += inner**2
        previous = mismatch
    return {b: (sizes[b], *sums[b]) for b in sizes}


def endpoint(x, count, upper):
    """Outward KL endpoint for the mean of iid [0,1] observations."""
    assert 0 < x < 1
    limit = -RISK.ln()+D("1e-30")
    inside = x
    outside = D(1) if upper else D(0)
    for _ in range(110):
        point = (inside+outside)/2
        divergence = x*(x/point).ln()+(1-x)*((1-x)/(1-point)).ln()
        if count*divergence > limit:
            outside = point
        else:
            inside = point
    assert 0 < outside < 1
    return outside


def bounds(bits, stats):
    """Control both relevant signs with one fixed witness per direction."""
    early = bits == 79
    turns, factor = strata(early)
    scale = D(len(turns)*ALLOWED)/factor
    m, negative, positive, pair = stats
    assert m < DRAWS and ROWS % 2 == 0
    observed = D(m)/DRAWS
    mass_low = scale*endpoint(observed, DRAWS, False)
    pair_upper = endpoint(D(pair)/(m*m*(ROWS//2)), ROWS//2, True)
    rho = D(MIN_EARLY if early else MIN_LATE)/POPULATION
    a = D(".05") if early else D(".10")
    print("Depth, H lower, paired moment upper", bits, round(mass_low, 12), round(pair_upper, 12))

    def deviation(numerator):
        clipped = endpoint(D(numerator)/(m*ROWS), ROWS, True)
        log_floor = (-a*clipped+((1-a).ln()+a)*pair_upper.sqrt())/rho
        loss = (1-(log_floor+RISK.ln()/m).exp())/(2*a)
        assert 0 < loss < D(".5")
        print("Sign numerator, empirical positive part upper, sublist loss",
              numerator, round(clipped, 12), round(loss, 12))
        return loss

    low = D(".5")-deviation(negative)
    removal = 2*low*(1-(-mass_low/2).exp())
    if early:
        mass_high = scale*endpoint(observed, DRAWS, True)
        high = D(".5")+deviation(positive)
        survival = (-mass_high*high-D(1)/(2*((1 << 20)-1))).exp()
        print("H upper, survival floor", round(mass_high, 12), round(survival, 12))
    else:
        survival = None
    print("Removal floor", removal)
    return removal, survival


def measure():
    live = census()[:POPULATION]
    rng = np.random.Generator(np.random.PCG64(20261225013))
    indices = rng.integers(0, POPULATION, ROWS, dtype="<u4")
    print("Rank LE u32 SHA256", sha256(indices).hexdigest())
    rows = live[indices].tolist()
    assert np.bincount(np.bitwise_count((live & -live)-1)).tolist() == list(HIST)
    del live
    table = wheel()
    stats = {}
    for early in (True, False):
        ks = positions(early, table)
        stats.update(sample(ks, rows, early))
    for b in DEPTHS:
        print("Depth, m, negative, positive, paired squares", b, stats[b])
        bounds(b, stats[b])
    assert stats == OBSERVED
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the sign and eligibility checks")
    with localcontext() as context:
        context.prec = 60
        measure()
