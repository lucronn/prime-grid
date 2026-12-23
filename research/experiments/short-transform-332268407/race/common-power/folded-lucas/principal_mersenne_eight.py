"""Extend the Mersenne sieve to b=8 and measure two-block partition carries."""

from collections import Counter
from hashlib import sha256
from time import process_time

from flint import fmpz
import numpy as np

from principal_mersenne_words import (
    BASELINE, NEW_SHA, OLD_SHA, POSITIVE, SIGNED, compare, factor_sweep, seven,
    sparse, survivor_blocks,
)


def extend():
    prior_count, excluded, reports = compare([
        ("positive", sparse(POSITIVE, False)),
        ("signed", sparse(SIGNED, True)),
        ("b=7", seven()),
    ])
    hits = factor_sweep(8, 1, 6)
    sieve = np.array(sorted(hits), dtype=np.int64)
    found = []
    initial, prior, current = sha256(), sha256(), sha256()
    raw_count = previous_count = remaining = bits = 0
    for raw, old in survivor_blocks(excluded, reports):
        initial.update(raw.astype("<u4").tobytes())
        prior.update(old.astype("<u4").tobytes())
        raw_count += len(raw)
        previous_count += len(old)
        lo, hi = np.searchsorted(sieve, [old[0], old[-1]+1])
        out = np.isin(old, sieve[lo:hi], assume_unique=True)
        found.extend(map(int, old[out]))
        new = old[~out]
        current.update(new.astype("<u4").tobytes())
        remaining += len(new)
        bits += int(new.sum())
    assert raw_count == BASELINE and initial.hexdigest() == OLD_SHA
    assert previous_count == prior_count == 7_630_497 and prior.hexdigest() == NEW_SHA

    # Independently check membership against each of the earlier trial pairs.
    fresh = []
    for p in sorted(hits):
        if p in reports or p in excluded:
            continue
        if all(pow(2, p, 2*b*p+1) != 1 for b in (1, 3, 4, 5)):
            fresh.append(p)
    assert found == fresh and len(fresh)+remaining == prior_count
    assert bits+sum(found) == 3_185_913_508_148_379
    witnesses = [p for p in found if p <= 335_701_273]
    witness_hash = sha256(np.asarray(witnesses, dtype="<u4").tobytes()).hexdigest()
    assert len(witnesses) == 56
    assert witness_hash == "3bcf9c1f862017622cb28d54242269e685563e1971cb398142c0616a2598ef9d"
    assert len(found) == 58_148 and remaining == 7_572_349
    assert current.hexdigest() == "486c492dabbc6518ddd2cad41c9c14b933511f6a429d050b1ef446c6a5b1454a"
    print("earlier witnesses confirmed", len(witnesses))
    print("new exclusions, remaining, bits", len(found), remaining, bits)
    print("excluded digest", sha256(np.asarray(found, dtype="<u4").tobytes()).hexdigest())
    print("remaining digest", current.hexdigest())
    return found


def verify_carry(p):
    """Locate the first carry in n+n at base q using only short projections."""
    q = 16*p+1
    place = q
    assert pow(2, p, q) == 1
    for i in range(1, 65):
        place *= q
        residue = pow(2, p, place)-1
        if 2*residue >= place:
            # Separate Lucas digit check using FLINT and integer digit conversion.
            digits = pow(fmpz(2), p, fmpz(place))-1
            assert int(digits) == residue
            for j in range(i+1):
                digits, digit = divmod(digits, q)
                assert (2*digit >= q) == (j == i)
            assert not digits
            return i
    raise ValueError(f"no early carry at {p}")


def main():
    began = process_time()
    found = extend()
    sieved = process_time()
    first = {}
    counts = Counter()
    for p in found:
        i = verify_carry(p)
        first.setdefault(i, p)
        counts[i] += 1
    assert sum(counts.values()) == len(found) and max(counts) == 18
    print("first carries", sorted(counts.items()))
    print("first and last examples", first[1], first[max(first)])
    print("sieve with replay / carries CPU s", round(sieved-began, 4),
          round(process_time()-sieved, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
