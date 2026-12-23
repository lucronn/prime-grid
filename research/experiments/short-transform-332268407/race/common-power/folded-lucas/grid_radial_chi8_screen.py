"""Extend the original walk's screen for reuse by grouped radial labels."""
from hashlib import sha256
from pathlib import Path
from time import perf_counter

import numpy as np
from flint import ctx, fmpz

from grid_radial_eisenstein import MASK_DIGEST
from grid_radial_theta import load_grid
from grid_radial_walk_extend import END, PACKED, coefficients
from grid_radial_walk_screen import extend
from grid_strip_holdout import small_primes

CUTOFF = 1 << 20
PRIMORIAL = fmpz.primorial_ui(CUTOFF)//2
FILE = Path(__file__).with_suffix(".mask")
MASK_HASH = "66ae58533db2bb7b40e8286f1653874fe3fabf2385e41eaae091a51448c5b5a2"
PROJECTION_HASH = "5e31c1d5777d00209d6215a569f6e11e7f82b6664111a451229b3452ca75ee13"


def saved_mask():
    raw = FILE.read_bytes()
    if sha256(raw).hexdigest() != MASK_HASH:
        raise ValueError("Unexpected radial screen")
    return np.frombuffer(raw, dtype="<u8")


def projections():
    q, shared, _ = load_grid()
    trial = np.array([p for p in small_primes(CUTOFF) if p > END], dtype=np.int64)
    product = PRIMORIAL//(fmpz.primorial_ui(END)//2)
    residues, table = coefficients(q, shared, trial, product)
    for i in (0, 31, 61):
        assert 2*(q % product)*(shared.multiplier(i) % product) % product == residues[i]
    records = np.column_stack((trial, table)).astype("<u4")
    assert sha256(records).hexdigest() == PROJECTION_HASH
    print("Prime rows, column count, SHA-256", records.shape, sha256(records).hexdigest())
    return records


def screen(records):
    data = PACKED.read_bytes()
    assert sha256(data).hexdigest() == MASK_DIGEST
    before = np.frombuffer(data, dtype="<u8")
    trial = records[:, 0].astype(np.int64)
    table = records[:, 1:].astype(np.int64)
    after = before & extend(trial, table)
    assert np.all((before | after) == before)
    for count in (55, 62):
        bits = (1 << count)-1
        old = int(np.bitwise_count(before & bits).sum())
        new = int(np.bitwise_count(after & bits).sum())
        print("Rows, previous, removed, left, conditional density ratio", count,
              old, old-new, new, old/new)
    print("Screen bits, mask digest", PRIMORIAL.bit_length(), sha256(after).hexdigest())
    assert np.array_equal(saved_mask(), after)
    return after


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ctx.threads = 1
    start = perf_counter()
    screen(projections())
    print("Elapsed seconds", round(perf_counter()-start, 3))
