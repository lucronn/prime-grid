"""Test the ten-track congruence as a predictor for individual prime labels."""
from math import gcd, lcm, prod
from random import Random

from flint import ctx, fmpz
import numpy as np

from grid_companion_powers import viewer_sieve
from grid_strip_holdout import Score, small_primes
from mersenne_grid_selection import LAST, WIDTH


TRACKS = 10
MODULUS = 11
SPAN = WIDTH*lcm(*range(1, TRACKS+1))*8
LENGTH = 1 << 19
FIRST = MODULUS*(1 << 26)+1
FINAL = FIRST+MODULUS*LENGTH-1
BLOCK = 1 << 13
PRIMES = tuple(small_primes(251))


def viewer_tracks():
    """Read the visualizer at the new maximum, one progression per d and residue."""
    assert SPAN == 660_582_720 and SPAN % MODULUS != 0
    shifts = [SPAN//d for d in range(1, TRACKS+1)]
    assert all(SPAN % d == 0 for d in range(1, TRACKS+1))
    assert {shift % MODULUS for shift in shifts} == set(range(1, MODULUS))
    assert FIRST + shifts[-1] > LAST
    assert all(FINAL + low < FIRST + high for high, low in zip(shifts, shifts[1:]))
    assert FINAL % MODULUS == 0 and LENGTH % BLOCK == 0
    # Within each line A = FINAL - residue - 11*i, in descending order.
    raw = viewer_sieve(FINAL+shifts[0], f"""
    for (const shift of {shifts}) {{
      for (let residue=0; residue<{MODULUS}; residue++) {{
        const flags=primeProgression({FINAL}+shift-residue,{LENGTH},{MODULUS});
        const packed=new Uint8Array(flags.length/8);
        for (let i=0; i<flags.length; i++) packed[i>>3] |= flags[i]<<(i&7);
        process.stdout.write(packed);
      }}
    }}
    """)
    packed = np.frombuffer(raw, dtype=np.uint8).reshape(TRACKS, MODULUS, LENGTH//8)
    for shift, rows in zip(shifts, packed, strict=True):
        yield shift, np.unpackbits(rows, axis=1, bitorder="little")


def screening(shift):
    """Strike each small-prime residue of the individual label n = A+shift."""
    live = np.ones((MODULUS, LENGTH), dtype=bool)
    live[shift % MODULUS] = False
    for p in PRIMES:
        if p != MODULUS:
            inverse = pow(MODULUS, -1, p)
            for residue in range(MODULUS):
                first = (FINAL+shift-residue)*inverse % p
                live[residue, first::p] = False
    return live


def blocks(rows):
    return rows.reshape(MODULUS, -1, BLOCK).sum(axis=2, dtype=np.int64)


def experiment():
    scores = {name: Score() for name in ("All", "Coprime to 11", "Survived through 251")}
    rng = Random(11)
    wheel = prod(PRIMES)
    checks = 0
    selected = np.full(LENGTH//BLOCK, BLOCK, dtype=np.int64)
    print("A interval, label extremes, viewer maximum", FIRST, FINAL,
          FIRST+SPAN//TRACKS, FINAL+SPAN, LAST)
    for shift, flags in viewer_tracks():
        live = screening(shift)
        assert not flags[shift % MODULUS].any() and not flags[~live].any()
        for residue in range(MODULUS):
            indices = [0, LENGTH-1, *rng.sample(range(1, LENGTH-1), 128)]
            for i in indices:
                n = FINAL-residue-MODULUS*i+shift
                assert flags[residue, i] == fmpz(n).is_prime()
                assert live[residue, i] == (gcd(n, wheel) == 1)
                checks += 1

        # The first line has A divisible by 11. Every prime survives both controls.
        totals = blocks(flags)
        positive, hits = totals.sum(axis=0), totals[0]
        scores["All"].add(MODULUS*selected, selected, positive, hits)
        scores["Coprime to 11"].add((MODULUS-1)*selected, selected, positive, hits)
        survivors = blocks(live)
        scores["Survived through 251"].add(survivors.sum(axis=0), survivors[0], positive, hits)

    # Independent unit-stride sieving of the ten disjoint intervals gave these counts.
    screened = scores["Survived through 251"]
    assert (screened.eligible, screened.picks) == (5_784_679, 578_567)
    assert all((s.positives, s.hits) == (2_795_656, 279_233) for s in scores.values())
    print("Strata by track and consecutive A block, FLINT and wheel checks",
          TRACKS*(LENGTH//BLOCK), checks)
    for name, score in scores.items():
        score.report(name)
        rate, filtered = score.positives/score.eligible, score.hits/score.picks
        other = (score.positives-score.hits)/(score.eligible-score.picks)
        print("Prime percentages for eligible, filtered and other eligible labels",
              *(round(100*x, 7) for x in (rate, filtered, other)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    ctx.threads = 1
    experiment()
