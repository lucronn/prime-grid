"""Test the aligned grid for powers, fresh divisors, and prime-density ceilings."""
from hashlib import sha256
from math import gcd
from random import Random
from statistics import mean, stdev
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_affine_depth import BITS, LEAVES, N, TWO, W
from grid_affine_slice import LIMIT, MULTIPLIERS, WIDTH, inputs, triangular
from grid_radial_walk import FILE, PROOF_DIGEST, SIZE
from grid_reciprocal_density import tree_product
from grid_strip_holdout import small_primes
from principal_factorial_screen import remainder_tree


NEXT = 1 << 22
MAX_U = 23_169
DRAWS = 32


def exclude_powers(first, step):
    """A common elementary check for every index, including the unscreened ones."""
    assert first % 8 == 5 and first % 9 == 4 and step % 72 == 0
    assert first+step*(WIDTH-1)*max(MULTIPLIERS) < fmpz(1) << (N+1)
    assert all(pow(a, 3, 9) != 4 for a in range(9))
    data = FILE.read_bytes()
    assert sha256(data).hexdigest() == PROOF_DIGEST
    factors = [int.from_bytes(data[i-64:i], "big") for i in range(SIZE, len(data)+1, SIZE)]
    assert len(set(factors)) == len(factors) == LEAVES
    assert all(p.bit_length() == BITS for p in factors)
    fifth = sum(p % 5 != 1 for p in factors)
    # Every prime exponent above 5 is coprime to at least one p-1 in each pair.
    smooth = 30**BITS
    pairs = sum(smooth % gcd(a-1, b-1) == 0
                for a, b in zip(factors[::2], factors[1::2]))
    assert (fifth, pairs) == (162_609, 101_657)
    assert 5*fifth*(BITS-1) > N+1 and 7*pairs*(BITS-1) > N+1
    print("Non-fifth witnesses, disjoint pairs, forced bits", fifth, pairs,
          fifth*(BITS-1), pairs*(BITS-1))


def probability_bound(s, multiplier):
    """Selberg square plus a Gaussian-ideal harmonic lower bound."""
    z_bits = 27_621_660-s//2
    log_z = z_bits*TWO.log()
    error = TWO**(2*z_bits-55_243_492+s)*(1+log_z)**2
    assert error < TWO**-120
    return 4*multiplier/(arb.pi()*(log_z-4))+error


def bounds(primes, count):
    assert N//2-110_852_908 == 55_243_497
    assert 100_000_000 < N*TWO.log()/arb(10).log()
    assert (N+1)*TWO.log()/arb(10).log() < 100_000_001
    # The tail over all integers beyond LIMIT telescopes to (LIMIT+1)/LIMIT.
    inert = TWO*(1+arb(1)/LIMIT)
    wheel = arb(1)
    fixed = arb(1)
    weights = [arb(1)]*((MAX_U+1)//2)
    for p in primes:
        if p % 4 == 3:
            inert *= 1+arb(1)/(p*p-1)
        elif p % 4 == 1:
            factor = (arb(p)/(p-1))**2
            fixed *= factor
            if W % p == 0:
                wheel *= factor
            else:
                for j in range(p//2, len(weights), p):
                    weights[j] *= factor
    inert *= (2*LEAVES/(TWO**(BITS-1)-1)).exp()
    assert sum(p.bit_length() for p in primes) <= 1_600_000
    raw = sum(probability_bound(0, inert*wheel*w) for w in weights)
    per = probability_bound(1_600_000, inert*fixed)
    print("Base C, sum of u weights, fixed C",
          *(v.str(14) for v in (inert*wheel, sum(weights), inert*fixed)))
    print("Unconditional union, fixed per-label, fixed union",
          *(v.str(14) for v in (raw, per, per*count)))
    assert raw < arb("0.003761") and per < arb("0.000001329")
    assert per*count < arb("0.00392")
    return inert*fixed


def initial(primes, scale, even, first, step):
    """Use affine strikes at all indices, then inspect just the triangular ones."""
    labels = triangular(1, WIDTH)
    assert len(labels) == 11_585 and labels[-1][1] == MAX_U
    period = fmpz.primorial_ui(LIMIT)
    assert period.bit_length() == 1_510_928
    y = int(even % fmpz.primorial_ui(MAX_U))
    primitive = [i for i, u in labels if gcd(y, u) == 1]
    assert len(primitive) == 11_094 and even % 4 == 2
    keep = np.ones(WIDTH, dtype=bool)
    tested = [p for p in primes if p > 19]
    a = remainder_tree(tested, first).tolist()
    b = remainder_tree(tested, step).tolist()
    for p, origin, stride in zip(tested, a, b, strict=True):
        offset = -origin*pow(stride, -1, p) % p
        keep[offset::p] = False
    live = [u for i, u in labels if keep[i]]
    assert len(live) == 2944 and all(gcd(y, u) == 1 for u in live)
    assert int(keep.sum()) == 15_895_594 and first % 109 == 0
    assert scale.bit_length() == 110_852_908
    print("Initial all, triangular, primitive, triangular survivors",
          int(keep.sum()), len(labels), len(primitive), len(live))
    return keep, live, period


def next_strip(keep, live, period, scale, even, first, step, primes, multiplier):
    """Check the saved row in two ways and 32 deterministic lifts of its mask."""
    assert 2*MAX_U < LIMIT and NEXT**2 < 2**63
    origins = remainder_tree(primes, first).tolist()
    strides = remainder_tree(primes, step).tolist()
    new_divisors = {}
    lookup = {(u*u-1)//8: u for u in live}
    for p, a, b in zip(primes, origins, strides, strict=True):
        offset = -a*pow(b, -1, p) % p
        keep[offset::p] = False
        for i in range(offset, WIDTH, p):
            if i in lookup:
                new_divisors.setdefault(lookup[i], p)
    saved = [u for i, u in lookup.items() if keep[i]]
    assert set(saved) == set(live)-new_divisors.keys()
    assert len(saved) == 2682 and int(keep.sum()) == 14_451_479
    print("After extension, all and triangular", int(keep.sum()), len(saved))
    print("New divisors (u, p)", list(new_divisors.items())[:5])
    split = [p for p in primes if p % 4 == 1]
    p = np.array(split, dtype=np.int64)
    q = remainder_tree(split, scale)
    y = remainder_tree(split, even)
    shift = remainder_tree(split, 2*period)
    roots = np.array([int(fmpz(-1).sqrtmod(d)) for d in split], dtype=np.int64)
    assert np.all(roots*roots % p == p-1)
    inverse = np.array([pow(a, -1, d) for a, d in zip(q.tolist(), split, strict=True)])
    normalized = y*inverse % p
    cycle = tree_product(p)
    assert 2*period*cycle+4 < (fmpz(1) << (N//2))//(4*scale)
    print("Next split prime count and period bits", len(split), cycle.bit_length())
    assert (period*cycle).bit_length() <= 3_780_026
    multiplier *= (arb(cycle)/tree_product(p-1))**2
    per = probability_bound(3_780_026, multiplier)
    print("Extended C, per-label and union",
          *(v.str(14) for v in (multiplier, per, per*len(saved))))
    assert per*len(saved) < arb("0.0041")
    # For each split p, u and v exclude four distinct shifts if u != v.
    rate = arb(tree_product(p-2))/cycle
    joint = arb(tree_product(p-4))/cycle
    count = len(live)
    expected = rate*count
    variance = count*rate*(1-rate)+count*(count-1)*(joint-rate**2)
    assert joint < rate**2 and variance > 0
    print("One period survival, expectation and SD",
          *(v.str(14) for v in (rate, expected, variance.sqrt())))
    print("Saved count deviation in SD", ((len(saved)-expected)/variance.sqrt()).str(9))

    def strikes(t):
        offsets = remainder_tree(split, t)
        row = (normalized+shift*offsets) % p
        residues = row*roots % p
        small = np.minimum(residues, p-residues)
        return set(small[small <= MAX_U].tolist()).intersection(live)

    assert strikes(0) == set(new_divisors)
    for u, divisor in list(new_divisors.items())[:5]:
        assert ((even % divisor)**2+((scale % divisor)*u)**2) % divisor == 0
    rng = Random(2310)
    counts = []
    for _ in range(DRAWS):
        t = fmpz(rng.randrange(int(cycle)))
        counts.append(count-len(strikes(t)))
    print("Fresh counts", counts)
    print("Mean, sample SD", mean(counts), stdev(counts))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    started = process_time()
    scale, even, first, step = inputs()
    exclude_powers(first, step)
    primes = list(small_primes(LIMIT))
    keep, live, period = initial(primes, scale, even, first, step)
    multiplier = bounds(primes, len(live))
    next_strip(keep, live, period, scale, even, first, step,
               [p for p in small_primes(NEXT) if p > LIMIT], multiplier)
    print("Single-thread CPU seconds", round(process_time()-started, 3))
