"""Replay the reflected 31-bit sweep on the saved Riesel grid."""
from argparse import ArgumentParser
from hashlib import sha256
from math import isqrt
from pathlib import Path
from time import perf_counter

import numpy as np
from flint import ctx, fmpz

from grid_proth_mixskip import AFTER, BEFORE, LIMIT, OFFSET, read_delta
from grid_strip_holdout import Score, small_primes
from paired_band import screened_masks
from proth_cm58wraplogreuse import clear, survivors
from proth_cm58wraplogtagband import native
from proth_diffusion_extension import selected
from sieve import BASE, COUNT, EXPONENT

FILE = Path(__file__).with_suffix(".u64le")
INTERVAL = (50_697_537, 81_507_897_728_041_027)
RECORD_SHA = "88e00b46ee4431abed8b48b8eee8bb70fcc234b43036221f48b408fb1627a895"
MASK_SHA = "550d0aa82627bb673d04ac23fd31d438b2832c4a054c7af6ce552eb5a2019083"


def spacing(mask, extra):
    """Compare the viewer's fixed shift on indices to new witnessed exclusions."""
    gap = 2310
    step = 1 << 20
    primes = list(small_primes(isqrt(COUNT)))
    by_index = Score()
    by_mask = Score()
    for lo in range(0, COUNT, step):
        hi = lo + step
        # The two neighbors can cross a block boundary. Omit the strip ends.
        first = max(0, lo-gap)
        last = min(COUNT, hi+gap)
        prime = np.ones(last-first, dtype=bool)
        if first == 0:
            prime[:2] = False
        for p in primes:
            start = max(p*p-first, (-first) % p)
            prime[start::p] = False
        begin = first//8
        live = np.unpackbits(mask[begin:(last+7)//8], bitorder="little")
        live = live[first-8*begin:last-8*begin].astype(bool)
        centers = np.flatnonzero(live[gap:-gap]) + gap
        removed = np.zeros(last-first, dtype=bool)
        left, right = extra.searchsorted([lo, hi])
        removed[extra[left:right]-first] = True
        outcome = removed[centers]
        for comparison, flags in ((by_index, prime), (by_mask, live)):
            chosen = flags[centers-gap] & flags[centers] & flags[centers+gap]
            counts = [len(centers), chosen.sum(), outcome.sum(), (outcome & chosen).sum()]
            comparison.add(*(np.array([n], dtype=np.int64) for n in counts))
    by_index.report("All three indices prime")
    by_mask.report("All three positions previously live")
    for score in (by_index, by_mask):
        assert (score.eligible, score.positives) == (10_871_566, 349_944)
    assert (by_index.picks, by_index.hits) == (35_930, 1143)
    assert (by_mask.picks, by_mask.hits) == (168_889, 5501)


def check_records(raw, mask):
    """Check each witness by ordinary positive powering, independent of the sieve."""
    words = np.frombuffer(raw, dtype="<u8")
    index, prime = words % COUNT, words // COUNT
    assert LIMIT < prime[0] and prime[-1] < 2*LIMIT
    assert (prime[1:] > prime[:-1]).all() and selected(mask, index).all()
    assert all(fmpz(q).is_prime() for q in prime.tolist())
    assert (BASE + 6*(COUNT-1))*(2*LIMIT-1) < 1 << 64
    for start in range(0, len(words), 1 << 15):
        part = slice(start, start+(1 << 15))
        q = prime[part]
        residue = np.ones_like(q)
        for bit in bin(EXPONENT)[2:]:
            residue = residue*residue % q
            if bit == "1":
                residue = 2*residue % q
        assert ((BASE + 6*index[part])*residue % q == 1).all()
    return words, index, prime


def replay(rebuild=False, export=False, compare=False):
    mask = np.frombuffer(screened_masks()[0], dtype=np.uint8)
    assert sha256(mask).hexdigest() == BEFORE
    if rebuild or export:
        raw, stats = native("proth_eta_band34.cpp", mask, "--riesel-31")
        assert tuple(map(int, stats.split())) == INTERVAL
    else:
        raw = FILE.read_bytes()
    assert sha256(raw).hexdigest() == RECORD_SHA
    words, index, prime = check_records(raw, mask)
    print("Records, SHA-256", len(words), sha256(raw).hexdigest())
    unique, counts = np.unique(index, return_counts=True)
    assert np.bincount(counts).tolist() == [0, 346_136, 5_593, 76]
    print("Distinct positions and multiplicities", len(unique), np.bincount(counts))
    delta = read_delta()
    archived = np.array([q*COUNT+i for i, q in delta if q < 2*LIMIT], dtype="<u8")
    assert np.isin(archived, words).all()
    previous = np.array([i for i, q in delta], dtype=np.uint64)
    clear(mask, previous)
    assert sha256(mask).hexdigest() == AFTER
    live = selected(mask, index)
    before = survivors(mask)
    extra = np.unique(index[live])
    assert len(archived) == 1825 and len(extra) == 349_957
    if compare:
        spacing(mask, extra)
    print("Prior witnesses in interval, repeated positions", len(archived), len(unique)-len(extra))
    print("Additional hits and distinct exclusions", int(live.sum()), len(extra))
    # Which of these also divide P_t on the wide positive strip?
    reflected = prime.astype(np.int64) - OFFSET - 4*index.astype(np.int64)
    shared = live & (reflected >= 0) & (reflected < 1 << 28)
    assert shared.sum() == 65_604 and len(np.unique(reflected[shared])) == 65_586
    q = prime[shared]
    t = reflected[shared].astype(np.uint64)
    powers = np.fromiter((pow(2, EXPONENT-1, int(p)) for p in q), dtype=np.uint64)
    assert ((1 + (2+3*t)*powers) % q == 0).all()
    print("New hits in common with the unsieved Proth strip", int(shared.sum()))
    examples = np.flatnonzero(shared)[:3]
    for j in examples:
        q, t, i = int(prime[j]), int(reflected[j]), int(index[j])
        assert (1 + (2+3*t)*pow(2, EXPONENT-1, q)) % q == 0
        assert (BASE+6*i)*pow(2, EXPONENT, q) % q == 1
        print("Shared divisor, Proth and Riesel indices", q, t, i)
    clear(mask, extra)
    after = survivors(mask)
    assert after == 10_521_988 and sha256(mask).hexdigest() == MASK_SHA
    assert before-after == len(extra) and not selected(mask, index).any()
    print("Remaining, conditional ratio and mask SHA-256", after, before/after, sha256(mask).hexdigest())
    if export and not FILE.exists():
        with FILE.open("xb") as stream:
            stream.write(raw)
    if rebuild or export:
        assert raw == FILE.read_bytes()
    return mask


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for this replay")
    parser = ArgumentParser()
    parser.add_argument("--rebuild", action="store_true")
    parser.add_argument("--export", action="store_true")
    args = parser.parse_args()
    ctx.threads = 1
    start = perf_counter()
    replay(args.rebuild, args.export, compare=True)
    print("Elapsed seconds", round(perf_counter()-start, 3))
