"""Select periodic bands through one million and measure later survival."""

from hashlib import sha256
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_aurif_tower import ROWS, WIDTH, first_columns, initial_mask, strike


def deciles(initial, screened):
    """Select the highest and lowest tenth of eligible groups by rate."""
    eligible = np.flatnonzero(initial)
    rank = np.argsort(screened[eligible] / initial[eligible], kind="stable")
    n = len(rank) // 10
    return eligible[rank[-n:]], eligible[rank[:n]]


def report_rows(gcd_mask, one_million_mask, start_mask, final_mask):
    """Freeze row ranks per sign, then compare to controls matched on b mod 3."""
    masks = (gcd_mask, one_million_mask, start_mask, final_mask)
    b = np.arange(ROWS.start, ROWS.stop)
    counts = np.array([[np.count_nonzero(mask & bit, axis=1) for mask in masks]
                       for bit in (1, 2)])
    totals = counts.sum(axis=(0, 2))
    baseline = totals[3] / totals[2]
    print("All signed inputs", totals.tolist(), "follow-up rate", baseline)
    chosen = [deciles(sign[0], sign[1]) for sign in counts]
    for edge, name in enumerate(("Top", "Bottom")):
        total = np.zeros(4, dtype=np.int64)
        expected = 0.0
        for sign, pair in zip(counts, chosen):
            rows = pair[edge]
            total += sign[:, rows].sum(axis=1)
            selected = np.zeros(len(b), dtype=bool)
            selected[rows] = True
            for residue in range(3):
                stratum = b % 3 == residue
                treated = sign[2, selected & stratum].sum()
                before, after = sign[2:, ~selected & stratum].sum(axis=1)
                expected += treated * (after / before)
        rate = total[3] / total[2]
        print(name, "rows", total.tolist(), "rate", rate, "relative", rate / baseline,
              "matched expected", expected, "observed/matched", total[3] / expected)
        print("Selected row counts by b mod 3, positive then negative",
              [np.bincount(b[pair[edge]] % 3, minlength=3).tolist() for pair in chosen])


def report_other_bands(starts, masks):
    """Use the same sign-specific ranking for columns and periodic bands."""
    b = np.arange(ROWS.start, ROWS.stop, dtype=np.int32)[:, None] % 60
    a = (starts[:, None] + np.arange(WIDTH, dtype=np.int32)) % 60
    for name, groups in (("Column", None), ("a+b", (a+b) % 60),
                         ("a-b", (a-b) % 60), ("a,b", 60*a+b)):
        total = np.zeros(len(masks), dtype=np.int64)
        for bit in (1, 2):
            if groups is None:
                counts = np.array([np.count_nonzero(mask & bit, axis=0) for mask in masks])
            else:
                size = int(groups.max())+1
                counts = np.array([np.bincount(groups[(mask & bit) != 0], minlength=size)
                                   for mask in masks])
            selected, _ = deciles(counts[0], counts[1])
            total += counts[:, selected].sum(axis=1)
        print(name, "top", total.tolist(), "rates", total[1:] / total[:-1])


def screens(starts):
    """Generate four snapshots with the tower sieve."""
    mask = initial_mask(starts)
    stages = [mask.copy()]
    for lo, hi in ((0, 1_000_000), (1_000_000, 5_000_000), (5_000_000, 10_000_000)):
        primes = [q for q in range(max(lo+1, 6251), hi+1, 6250) if fmpz(q).is_prime()]
        hits = sum(strike(mask, starts, q) for q in primes)
        print("Upper limit, primes, striking primes, digest", hi, len(primes), hits,
              sha256(mask).hexdigest())
        stages.append(mask.copy())
    assert sha256(stages[1]).hexdigest() == "d927499b08a1789f6edd93502dee77804ae0d7f5d2a14b17def57f704c8d0f08"
    assert sha256(stages[3]).hexdigest() == "25d198da0626974819d5e0d73030b5ef209b3dbe4945844a8c09a615c6b1e7bc"
    return stages


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    columns = np.fromiter(first_columns(), dtype=np.int32)
    base, ranked, first, last = screens(columns)
    report_rows(base, ranked, ranked, first)
    report_rows(base, ranked, first, last)
    report_other_bands(columns, (base, ranked, first, last))
    print("CPU seconds", process_time()-start)
