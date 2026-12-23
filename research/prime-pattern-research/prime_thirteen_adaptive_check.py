"""Independent membership, score and integer-quota checks for adaptive lines."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from flint import fmpz
import numpy as np

from mersenne import screened_probability
from prime_thirteen_coverage import ARCHIVE, REPORTS, read_snapshot
from prime_thirteen_coverage_replay import MILLION, extended_hits, records
from prime_thirteen_euler import digits
from prime_thirteen_first import verify_divisor


def membership(rows, start, stop, a, b):
    """Use archived odd primes and complete the outer edges with FLINT."""
    pad = 30_030*13*6
    low, high = a-pad, b+pad
    result = np.zeros((high-low)//2, dtype=np.uint8)
    i, j = rows["p"].searchsorted([low, high])
    result[(rows["p"][i:j]-low)//2] = 1
    for x, y in [(low, start), (stop, high)]:
        if y > x:
            result[(x-low)//2:(y-low)//2] = np.fromiter(
                (fmpz(t).is_prime() for t in range(x+1, y, 2)), dtype=np.uint8)
    return result, low


def counts(p, prime, low):
    sets = {m: {m*j for j in range(-6, 7) if j} for m in range(1, 14)}
    index = (p.astype(np.int32)-low)//2
    scores = {}
    for m, offsets in sets.items():
        scores[m] = sum(prime[index+15_015*d] for d in offsets)
    # For each larger step first choose its most successful compatible partner.
    best = np.zeros(len(p), dtype=np.uint8)
    for m, offsets in sets.items():
        allowed = [scores[j] for j in range(1, m) if offsets.isdisjoint(sets[j])]
        if allowed:
            best = np.maximum(best, scores[m]+np.maximum.reduce(allowed))
    return best


def quarter(score, targets):
    bins = np.bincount(score, minlength=25)
    wins = np.bincount(score[targets], minlength=25)
    remaining = len(score)
    total = Fraction()
    for n, w in zip(bins[::-1], wins[::-1], strict=True):
        if n:
            take = min(remaining, 4*int(n))
            total += Fraction(take*int(w), 4*int(n))
            remaining -= take
        if not remaining:
            return total
    raise AssertionError("missing quota")


def replay(rows, hits, inventory=None):
    if inventory is None:
        start, first, stop = 500_000, 3*MILLION, 84*MILLION
        expected = "6ad3fd82da5be6e667ce93a08b126085fa6989ae07ea1406b3ce039dfaabff23"
    else:
        start = first = 333*MILLION
        stop = 450*MILLION
        expected = "6284e44d069f8ca9178d96d9bbd80b50e2a6fef2a21e34d5b77d2aaee7ab997a"
    digest = sha256()
    hits_kept = Fraction()
    available = []
    for a in range(first, stop, 8*MILLION):
        b = min(a+8*MILLION, stop)
        prime, low = membership(rows, start, stop, a, b)
        lo, hi = rows["p"].searchsorted([a, b])
        ok = rows["k"][lo:hi] == 0
        if inventory is None:
            ok |= rows["k"][lo:hi] >= 17
            ok &= rows["p"][lo:hi] != 15_113_803
        p = rows["p"][lo:hi][ok]
        score = counts(p, prime, low)
        digest.update(score)
        if inventory is None:
            targets = np.isin(p, REPORTS)
        else:
            targets = hits[lo:hi][ok] == 0
            i, j = inventory.searchsorted([a, b])
            loc = p.searchsorted(inventory[i:j])
            assert np.array_equal(p[loc], inventory[i:j])
            available.append(score[loc])
        for m in range(a, b, MILLION):
            left, right = p.searchsorted([m, m+MILLION])
            for remainder in (1, 3):
                group = p[left:right] % 4 == remainder
                hits_kept += quarter(score[left:right][group], targets[left:right][group])

    assert digest.hexdigest() == expected
    print("Score SHA-256, selected targets", expected, float(hits_kept))
    if inventory is not None:
        ranking = np.concatenate(available)
        leaders = inventory[ranking == ranking.max()]
        assert len(leaders) == 15 and leaders[0] == 337_597_459 and ranking.max() == 18
        print("Top available exponents", leaders.tolist())


def examples():
    for p, m, n, score in [(393_371_549, 1, 8, 19), (337_597_459, 8, 13, 18)]:
        print("Exponent, digits", p, digits(p))
        sites = {p+d*30_030*k for d in (m, n) for k in range(-6, 7) if k}
        assert len(sites) == 24 and fmpz(p).is_prime()
        assert sum(fmpz(x).is_prime() for x in sites) == score
    for q in (6_901_310_455_657, 506_404_503_375_857):
        k, rem = divmod(q-1, 2*393_371_549)
        assert not rem and verify_divisor(393_371_549, k) == q and fmpz(q).is_prime()
        print("PrimeNet divisor and k", q, k)
    print("Generic TF76 odds, one in", 1/screened_probability(337_597_459, 76))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    args = parser.parse_args()
    data = records(args.folder/"records.bin")
    cut = data["p"].searchsorted(333*MILLION)
    replay(data[:cut], data["k"][:cut])
    _, listed = read_snapshot(args.archive)
    replay(data[cut:], extended_hits(data[cut:], args.folder/"more.bin"), listed)
    examples()
