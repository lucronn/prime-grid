"""Generate prime-search candidates in the six-field range and check the fixed witness."""

from hashlib import sha256
from itertools import count, islice
from math import comb, prod
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
from flint import arb, ctx, fmpz

HERE = Path(__file__).resolve().parent
PHI = HERE.parents[1]/"phi10"
sys.path.insert(0, str(PHI))
sys.path.insert(0, str(Path.home()/"Projects/eff-prime-search"))
import packed
from cyclotomic_quartets import BOUND, M, build, trial
from gfn_quartets import SIZE, candidate, progression

MASK = HERE/"grid_phi10_survivors.bits"


def odd(x):
    return x//(x & -x)


def axes():
    items = (a for a in count(912_988, 2)
             if a % 11 in (3, 8) and odd(a) > 3 and fmpz(odd(a)).is_prime())
    values = list(islice(items, 120))
    assert len(set(map(odd, values))) == 120 and SIZE == comb(120, 4)
    assert values[0] == 913_058 and values[-1] == 919_916
    return values


def bounds(values):
    for b in (prod(values[:4]), prod(values[-4:])):
        assert b % 2 == 0 and b % 3 and b < 1 << 80
        assert 2*packed.bound(b, M) < packed.Q
        x = pow(b, M, 11)
        assert x == 4 and (x**4-x**3+x*x-x+1) % 11 == 7
        # The ratio to B^(4M) lies between 1-B^(-M) and 1.
        logarithm = 4*M*arb(b).log()
        digits = ((logarithm + arb(0, arb(2)**-160))/arb(10).log()).floor()
        print("Base, digits, coefficient bound / Q", b,
              int(digits.unique_fmpz())+1, packed.bound(b, M)/packed.Q)


def row_check(entries, primes, count):
    # The engine visits primes in increasing order and records the first
    # strike as (q-1)/(2*M). Select rows before looking at the last four bits.
    cutoff = 1 << 40
    early = (entries == 0) | (entries > (cutoff-1)//(2*M))
    final = entries == 0
    expected = SIZE*prod(1-4*M/(q-1) for q in primes)
    later = prod(1-4*M/(q-1) for q in primes if q > cutoff)
    print("Survivors at 40 bits, 44 bits, model from start, model from 40 bits",
          early.sum(), final.sum(), expected, early.sum()*later)

    # Each row holds j distinct quartets with the same three larger indices.
    lengths = np.fromiter((j for l in range(3, count) for k in range(2, l)
                           for j in range(1, k)), dtype=np.int32)
    assert len(lengths) == comb(count-1, 3) and lengths.sum() == SIZE
    offsets = lengths.cumsum()-lengths
    first = np.add.reduceat(early, offsets, dtype=np.int32)
    last = np.add.reduceat(final, offsets, dtype=np.int32)
    assert (last <= first).all() and (first <= lengths).all()
    dense = (lengths >= 16) & (4*first >= 3*lengths)
    # Match the reference survival rate by length, weighting by the number
    # of positions selected in each length stratum.
    totals = np.bincount(lengths, weights=first)
    retained = np.bincount(lengths, weights=last)
    selected = np.bincount(lengths[dense], weights=first[dense], minlength=len(totals))
    assert (totals[16:] > 0).all()
    matched = (selected[16:]*retained[16:]/totals[16:]).sum()
    print("Dense rows, early survivors, later survivors, expected at matched lengths",
          dense.sum(), first[dense].sum(), last[dense].sum(), matched)
    return final


def sieve(values):
    primes = progression(BOUND, 10*M)
    counts = dict(tenth=len(primes), twelfth=sum((q-1) % (12*M) == 0 for q in primes))
    payload = " ".join(map(str, values+primes)).encode()
    with TemporaryDirectory() as temp:
        executable = Path(temp)/"sieve"
        build(executable)
        # A small fraction of these q also trigger the engine's separate Phi_12 check.
        raw, summary, timing = trial(executable, "separate", payload, counts)
    print("Trial primes, incidences, timings", counts, summary["10"], timing)
    entries = np.frombuffer(raw, dtype="<u4", count=SIZE)
    assert np.count_nonzero(entries) == summary["10"]["excluded"]
    return row_check(entries, primes, len(values))


def report(values, alive):
    ranks = np.flatnonzero(alive)
    print("Count, rank sum, first, last", len(ranks), ranks.sum(), ranks[0], ranks[-1])
    for rank in (int(ranks[0]), int(ranks[-1])):
        item = candidate(values, rank)
        print("Survivor", item, "odd inputs", [odd(values[i]) for i in item["indices"]])
    mask = np.packbits(alive, bitorder="little").tobytes()
    print("Packed mask bytes, SHA256", len(mask), sha256(mask).hexdigest())
    return mask


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions and optional --record for a new mask")
    ctx.threads = 1
    ctx.prec = 130
    values = axes()
    bounds(values)
    mask = report(values, sieve(values))
    if sys.argv[1:]:
        with TemporaryDirectory(dir=HERE) as temp:
            source = Path(temp)/"survivors"
            source.write_bytes(mask)
            MASK.hardlink_to(source)
    assert MASK.read_bytes() == mask
