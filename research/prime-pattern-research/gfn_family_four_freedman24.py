"""Check an upper tail for all selective rectangles under the shared gate model."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, prod
from random import Random
from time import process_time

import numpy as np
from flint import fmpz
from gmpy2 import is_prime, jacobi, powmod

import gfn_family_four_even as family
import gfn_family_four_selective_stock24 as pricing


SIDE = 2675
DRAWS = 1 << 20
SAMPLE = 1 << 15
THRESHOLD = 16_100
START = 1 << 18
BANDS = 42
EXCEPTIONS = 10_000
SURVIVAL = F(11, 20)
KEY_SHARE = F(692427, 10**6)


def pack(bits):
    array = np.fromiter(bits, dtype=np.uint8)
    return int.from_bytes(np.packbits(array, bitorder="little").tobytes(), "little")


def gates(seed):
    """Every proposed integer t has unconditional accepted mass 1/(42t)."""
    rng = Random(seed)
    accepted = []
    digest = sha256()
    proposals = 0
    for _ in range(DRAWS):
        low = START << rng.randrange(BANDS)
        t = rng.randrange(low, 2*low)
        if rng.randrange(t) >= low:
            continue
        proposals += 1
        q = (t << 24)+1
        if is_prime(q) and fmpz(q).is_prime():
            accepted.append(q)
            digest.update(t.to_bytes(8, "little"))
    assert accepted and max(accepted) < 1 << 84
    print("Seed, harmonic acceptances, prime draws, distinct, t digest",
          seed, proposals, len(accepted), len(set(accepted)), digest.hexdigest())
    return accepted


def negative_symbols(p, primes, reciprocity):
    if not reciprocity:
        return pack(jacobi(p, q) < 0 for q in primes)
    # Since q is 1 modulo 8, the symbol of two is positive, and
    # for odd p the sign is determined by q modulo p.
    if p == 2:
        return 0
    squares = {i*i % p for i in range(1, p)}
    return pack(q % p not in squares for q in primes)


def axis_masks(axis, masks):
    keys = []
    for n, factors in axis.items():
        assert prod(factors) == n
        value = 0
        for p in factors:
            value ^= masks[p]
        keys.append((n, value))
    return keys


def sample(x, y, run):
    primes = gates(20261224501+run)
    targets = []
    for q in primes:
        twist = powmod(2, (q-1)//4, q)
        assert twist in (1, q-1)
        targets.append((twist != 1) ^ bool((q >> 24) & 1))
    target = pack(targets)
    seeds = {p for table in (x, y) for row in table.values() for p in row}
    assert len(seeds) == 82
    masks = {p: negative_symbols(p, primes, run == 1) for p in seeds}
    left, right = (axis_masks(axis, masks) for axis in (x, y))
    rng = Random(20261224511+run)
    counts = []
    changed = 0
    digest = sha256()
    for i in range(SAMPLE):
        a, left_mask = rng.choice(left)
        b, right_mask = rng.choice(right)
        negative = left_mask ^ right_mask
        mismatches = negative ^ target
        hits = len(primes)-mismatches.bit_count()
        counts.append(hits)
        digest.update((a*b).to_bytes(8, "little")+hits.to_bytes(4, "little"))
        # Check a different gate for each draw by direct exponentiation.
        j = 1009*i % len(primes)
        q = primes[j]
        t = q >> 24
        sign = powmod(4*(a*b)**4, t << 21, q)
        compatible = sign == (q-1 if t & 1 else 1)
        assert compatible == (((mismatches >> j) & 1) == 0)
        assert bool((negative >> j) & 1) == (jacobi(a*b, q) < 0)
        untwisted = ((negative >> j) & 1) == (t & 1)
        changed += compatible != untwisted
    print("Axis seed, min, mean, max, changed direct controls, sample digest",
          20261224511+run, min(counts), sum(counts)/SAMPLE, max(counts), changed,
          digest.hexdigest())
    assert changed > 0 and min(counts) >= THRESHOLD


def bounds():
    """Use a continuous lower bound for the exponent over every feasible key count."""
    assert START << BANDS == 1 << 60
    assert SIDE == family.SIZE and family.CAP == 3
    variance = family.twist.variance(max_twos=6, start=START)
    excess = variance-F(1, 4)
    assert excess < F(5, 32)
    variance_rate = F(1, 2)+F(5, 32)
    largest = KEY_SHARE
    required = 1_545_090/largest
    smallest = required/SIDE**2

    def slope(s):
        return 4_442_222*s+585_447

    gap = required-SURVIVAL*slope(largest)-(1-SURVIVAL)*EXCEPTIONS/smallest
    assert gap > 203_232
    exponent = smallest*gap**2/(2*slope(smallest)*(variance_rate+largest*gap/(3*START)))
    assert exponent > 3912
    print("Minimum key share, net slope gap, uniform exponent",
          float(smallest), float(gap), float(exponent))

    with localcontext(prec=54):
        mean = D(DRAWS)*(D(20)/11).ln()/BANDS
        chernoff = THRESHOLD*(THRESHOLD/mean).ln()-THRESHOLD+mean
        missed = D(SAMPLE)*EXCEPTIONS/SIDE**2
        assert THRESHOLD > mean and chernoff > 45 and missed > 45
        draws_risk = 2*(SAMPLE+1)*D(-45).exp()
        gate_risk = (2*SIDE*D(2).ln()-3912).exp()
        print("Sign null mean, exponent, axis exponent", float(mean), float(chernoff), float(missed))
        print("Rounded two-sample risk and all-rectangle risk", draws_risk, gate_risk)
        assert draws_risk+gate_risk < D("2e-15")


def reprice():
    """Use a common support fraction for all quotas above the smallest one."""
    trim = F(412911+415469+412826+421805, 429338+431957+429377+439814)
    fixed = 1-(1-trim)*SIDE/227
    fractions = KEY_SHARE, fixed+(1-fixed)*KEY_SHARE
    # Each pair is (base in sixteenths, quota, campaign years rounded down).
    immediate = ((1351, 1_547_383, 92_073), (1351, 1_563_021, 92_986))
    deferred = ((1353, 1_545_090, 91_899), (1354, 1_559_549, 92_810))
    repeat = ((1353, 1_545_090, 91_902), (1353, 1_560_705, 92_815))
    cases = (("Immediate", pricing.RECEIPTS, (immediate, immediate)),
             ("Deferred", pricing.DEFERRED, (deferred, repeat)))
    with localcontext(prec=68):
        runs = pricing.jumps()
        largest = [D(0), D(0)]
        for rule, receipts, menus in cases:
            for panel, (price, menu) in enumerate(zip(pricing.timings(receipts), menus, strict=True), 8):
                rate, setup = price
                for tick, k, years in menu:
                    assert k >= 1_545_090
                    base = ceil(D(2)**(D(tick)/16-46))
                    assert (base-1)**16 < 1 << (tick-46*16) <= base**16
                    limits = [pricing.bound(k, rate, setup, runs, base=base, fraction=f)
                              for f in fractions]
                    print(rule, panel, tick/16, k, *(round(v, 8) for v in limits))
                    for i, value in enumerate(limits):
                        largest[i] = max(largest[i], value/years)
        print("Effective fractions, maximum percentages, speedups",
              *(float(f) for f in fractions), *(float(v*100) for v in largest),
              *(float(1/(1-v)) for v in largest))
        assert max(largest) < D(".001")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    bounds()
    axes = family.axes()
    for replication in range(2):
        start = process_time()
        sample(*axes, replication)
        print("Sample CPU seconds", process_time()-start)
    reprice()
