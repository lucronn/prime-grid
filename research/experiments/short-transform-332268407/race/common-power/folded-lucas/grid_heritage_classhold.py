"""Measure split-prime class weights on disjoint bands over 1 + 127*4^k."""
from argparse import ArgumentParser
from math import isqrt
from time import process_time

import gmpy2 as g
import numpy as np
from flint import arb, ctx, fmpz

from grid_heritage_binary import P, WIDTH, model
from grid_heritage_quintic import local
from grid_heritage_rebase import extended
from grid_heritage_sanity import FIRST, digest, exponent_sum, small_primes, strikes, summary

DEPTH = 22
FIRST_ELIGIBLE = 332_192_800
LEVELS = (0, 1, 2, 4, 8, 16)
MASK_21 = "873300130deeed183ae1db631b426bfd01dbc88d4f2452896064971529c3e4d0"
MASK_22 = "f3e60cd371abb829e4fe61af46140ac0548389bf9504f14842cdcfbd031566cd"
METADATA = {
    21: (73_586, MASK_21, (10_619_413, 6_991_024, 2_631_206_158_687_722), 4_240_325_412_717_544),
    22: (140_336, MASK_22, (10_141_562, 6_677_069, 2_513_045_429_555_291), 4_049_480_272_402_012),
}


def order(q):
    """Independently certify the exact step between successive hits."""
    period = (q - 1) // 2
    for p, exponent in fmpz(period).factor():
        prime = int(p)
        for _ in range(exponent):
            shorter = period // prime
            if pow(4, shorter, q) != 1:
                break
            period = shorter
    return period


def representation(q):
    """Return y for q=x^2+127*y^2, or zero. q is odd and splits."""
    for y in range(1, isqrt(q // P) + 1):
        rem = q - P*y*y
        x = isqrt(rem)
        if x*x == rem:
            assert (q % 8 == 1) == (y % 4 == 0)
            if q % 4 == 1:
                sign = 1 if q % 8 == 1 else -1
                assert pow(-P, (q-1)//4, q) == sign*g.jacobi(P, x) % q
            return y
    return 0


def tally(live, bits, verify, observed):
    """Check an octave. Frozen counts include all concurrent divisors."""
    lower = 1 << (bits - 1)
    upper = 1 << bits
    old = live.copy()
    stats = np.zeros((len(LEVELS), 9), dtype=np.float64)
    primes = 0
    blocked = 0
    for q in small_primes(upper):
        if q <= lower:
            continue
        primes += 1
        if verify:
            assert fmpz(q).is_prime()
        if pow(-P, (q-1)//2, q) != 1:
            continue
        y = representation(q)
        if verify:
            assert local(q, int(fmpz(-P).sqrtmod(q))) == bool(y)
        step = order(q)
        allowed = pow(-P, step, q) == 1
        if y and y % 4 == 0 and pow(-P, (q-1)//4, q) != 1:
            assert not allowed
            blocked += 1
        first = cells = covered = removed = 0
        if allowed:
            # Only the first marked residue is needed once step is known exactly.
            first, _ = next(strikes(q))
            assert 0 <= first < step
            j = FIRST + 2*first
            assert (1 + pow(2, j+7, q) - pow(2, j, q)) % q == 0
            assert pow(4, step, q) == 1
            if y % 4 == 2:
                assert step % 2 == 0
                assert pow(-P, (q-1)//4, q) == (-1 if j % 4 else 1) % q
            part = live[first::step]
            cells = len(part)
            covered = int(old[first::step].sum())
            removed = int(part.sum())
            if verify:
                # Keep the most restrictive observed class on the original
                # 20-bit pool, even after an earlier prime removed the label.
                level = min(32, 2*(y & -y)) if y else 1
                region = observed[first::step]
                np.minimum(region, level, out=region)
                for offset in np.flatnonzero(part):
                    assert P*g.powmod(2, j+2*step*int(offset), q) % q == q-1
            part[:] = False
        # Column 2 compares to a uniform nonzero quadratic parameter. Column 5
        # is the frequency for a uniform exponent over the exact period.
        measures = (1, 2/(q-1), allowed, step*2 == q-1, int(allowed)/step,
                    cells, covered, removed > 0, removed)
        stats[0] += measures
        if y:
            for i, f in enumerate(LEVELS[1:], 1):
                if y % f:
                    break
                stats[i] += measures
    assert stats[0, 8] == int(old.sum()) - int(live.sum())
    assert primes == METADATA[bits][0]
    if verify:
        assert primes == sum(bool(fmpz(q).is_prime()) for q in range(lower+1, upper, 2))
    print("New trial primes, quartic obstructions at f=4", bits, primes, blocked)
    report(stats)
    return stats, blocked


def report(stats):
    print("f, split count and harmonic weight, occupied, full period, inverse-step sum, "
          "raw cells, frozen hits, distinct witnesses, new exclusions")
    for f, row in zip(LEVELS, stats):
        print(f, *(round(v, 10) if i in (1, 4) else int(v) for i, v in enumerate(row)))
    print("Percent of split totals by class")
    for f, row in zip(LEVELS[1:], stats[1:]):
        print(f, *(round(x, 5) for x in 100*row/stats[0]))


def screened(verify=False):
    """Return the 22-bit survivor mask, index i corresponds to j=FIRST+2*i."""
    live = extended()
    assert len(live) == WIDTH // 2
    observed = np.where(live, np.uint8(64), np.uint8(0)) if verify else None
    total = np.zeros((len(LEVELS), 9), dtype=np.float64)
    blocked = 0
    for bits in range(21, DEPTH+1):
        start = process_time()
        rows, exclusions = tally(live, bits, verify, observed)
        print("Octave CPU seconds including checks", process_time()-start)
        total += rows
        blocked += exclusions
        _, fingerprint, prefix, lower = METADATA[bits]
        assert digest(live) == fingerprint and live[-1]
        assert summary(live) == prefix
        assert exponent_sum(live) + 6*int(live.sum()) == lower
        print("Through", bits, "bits, digest and sum of j+6", fingerprint, lower)
        model(live, bits)
    print("Combined")
    report(total)
    assert blocked == 2_678
    assert total[:, 8].tolist() == [999_485, 197_478, 97_966, 48_050, 24_119, 10_657]
    if verify:
        assert np.array_equal(observed == 64, live)
        bins = np.zeros(65, dtype=np.int64)
        for chunk in np.split(observed, 64):
            bins += np.bincount(chunk, minlength=65)
        passing = [int(bins[f+1:64].sum()) for f in LEVELS]
        assert passing == [999_485, 190_192, 93_936, 46_003, 23_036, 10_221]
        print("Newly excluded labels with all observed factors passing", passing)
    return live


def with_boundary(live):
    """Include the even exponents with exactly 100 million decimal digits."""
    assert len(live) == WIDTH//2 and digest(live) == MASK_22
    exponents = range(FIRST_ELIGIBLE, FIRST, 2)
    # For these j, (127*2^j + 1)/(127*2^j) is between 1 and 1+10^-20.
    for j, digits in zip(range(FIRST_ELIGIBLE-2, FIRST+1, 2),
                         (99_999_999, 100_000_000, 100_000_000, 100_000_001), strict=True):
        log_value = (arb(P).log()+j*arb(2).log())/arb(10).log()
        assert digits-1 < log_value and log_value+arb("1e-20") < digits
    product = g.primorial(1 << DEPTH)
    for j in exponents:
        assert g.gcd(1+P*g.powmod(2, j, product), product) == 1
    for q in small_primes(1 << DEPTH):
        for j in exponents:
            assert (1+pow(2, j+7, q)-pow(2, j, q)) % q
    return np.concatenate((np.ones(len(exponents), dtype=bool), live))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="independently check all trial primes and new exclusions")
    args = parser.parse_args()
    ctx.threads = 1
    ctx.prec = 160
    eligible = with_boundary(screened(verify=args.verify))
    print("Including boundary, first j, survivors, digest",
          FIRST_ELIGIBLE, int(eligible.sum()), digest(eligible))
    model(eligible, DEPTH, first=FIRST_ELIGIBLE)
