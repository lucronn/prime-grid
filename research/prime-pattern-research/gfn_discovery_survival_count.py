"""Narrow harmonic intervals for an independent 79–83 bit progression count."""

from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
from math import gcd, prod
from random import Random

from flint import fmpz
import gmpy2 as mp
import numpy as np

import gfn_progression_gram as gram


TRIALS = 1 << 19
SEED = 202612212916
HITS = 58_021
DIGEST = "c1e9d7c49b6f560195152f21c31a38210c92e911416276fa32edad3472e455d6"
SECOND = prod((19, 23, 29, 31))
PERIOD = gram.PERIOD*SECOND
ALLOWED = gram.ALLOWED*prod((18, 22, 28, 30))


def law():
    ends = [int(mp.iroot(1 << j, 8)[0]) for j in range(55*8, 59*8+1)]
    assert all(x**8 <= 1 << j < (x+1)**8 for j, x in enumerate(ends, 55*8))
    assert ends[0] == 1 << 55 and ends[-1] == 1 << 59
    turns = [(a, b, (b-a+PERIOD-1)//PERIOD) for a, b in pairwise(ends)]
    factor = min(a//n for a, _, n in turns)
    assert all((n-1)*PERIOD < b-a <= n*PERIOD and 0 < factor*n <= a for a, b, n in turns)
    scale = Fraction(len(turns)*ALLOWED, factor)
    return turns, factor, scale


def toy():
    """Enumerate wheel pairs and every turn, including incomplete ends."""
    for a, b in ((17, 21), (21, 42), (42, 81)):
        turns = (b-a+14)//15
        factor = 10
        assert factor*turns <= a
        weights = {}
        for r in range(3):
            for s in range(5):
                if (16*r+1) % 3 == 0 or (16*s+1) % 5 == 0:
                    continue
                residue = r+3*((s-r)*2 % 5)
                for j in range(turns):
                    k = a+(residue-a) % 15+15*j
                    if k < b:
                        assert k not in weights
                        weights[k] = Fraction(factor*turns, k)/(turns*8*3)
        assert weights == {k: Fraction(factor, 24*k) for k in range(a, b) if gcd(16*k+1, 15) == 1}


def measure():
    turns, factor, scale = law()
    first = gram.wheel()
    residues = np.arange(SECOND, dtype="<u8")
    second = residues[np.gcd((residues << 24)+1, SECOND) == 1].tolist()
    assert len(first)*len(second) == ALLOWED and gcd(gram.PERIOD, SECOND) == 1
    inverse = pow(gram.PERIOD, -1, SECOND)
    old_turns, old_factor = gram.strata(False)
    old_scale = Fraction(len(old_turns)*gram.ALLOWED, old_factor)
    print("Period, allowed, factor, normalizer, gain", PERIOD, ALLOWED, factor,
          scale, float(old_scale/scale))
    rng = Random(SEED)
    retained = []
    tested = 0
    for _ in range(TRIALS):
        a, b, count = rng.choice(turns)
        r, s = rng.choice(first), rng.choice(second)
        residue = r+gram.PERIOD*((s-r)*inverse % SECOND)
        k = a+(residue-a) % PERIOD+PERIOD*rng.randrange(count)
        if k >= b or rng.randrange(k) >= factor*count:
            continue
        tested += 1
        q = (k << 24)+1
        if fmpz(q).is_prime():
            assert mp.is_prime(q)
            retained.append(k)
    digest = sha256(np.asarray(retained, dtype="<u8")).hexdigest()
    print("Trials, tested, count, distinct, digest", TRIALS, tested,
          len(retained), len(set(retained)), digest)
    print("Observed mass", float(scale*len(retained)/TRIALS))
    return len(retained), digest


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable sampler checks")
    toy()
    assert measure() == (HITS, DIGEST)
