"""Compare the densest columns with matched groups in the public 42-bit inventory."""

from argparse import ArgumentParser
from collections import Counter
import csv
from fractions import Fraction
from math import comb
from pathlib import Path

from flint import arb, ctx, fmpz
import numpy as np

from gfn_discovery_field_forecast import SCREEN42, advance, digest
from gfn_discovery_field_reverse import rebuild
from gfn_discovery_parity_grid import VARIABLE, axis, family_ranks, select, unpack
from prime_thirteen_directions import STEP
from prime_thirteen_geometry_replay import OFFSETS, public_screen


# One witness per center from the complete census, in the signed grid order.
CORE = ((649, 753), (1217, 393), (430, 2007), (234, 960), (164, 1068), (152, 2516))
HALF = ((14, 1572), (91, 1759), (324, 1991), (563, 2596), (592, 1207),
        (772, 2185), (1051, 1207), (1132, 254), (1155, 844), (1360, 1908),
        (1785, 479), (1793, 2108), (2094, 2141), (2592, 2064))


def verified_cells(columns, rows):
    index = {value: j for j, (value, _) in enumerate(columns)}
    cells = {}
    for a, b in CORE + HALF:
        assert rows[a].unique >> b & 1
        center_is_core = (a, b) in CORE
        base = rows[a].key*columns[b][0]
        x = base//rows[a].d if center_is_core else base//2
        offsets = [t//STEP for t in OFFSETS if fmpz(x+t).is_prime()]
        assert len(offsets) == 6
        for i, row in enumerate(rows):
            candidate = x*row.d if center_is_core else base
            triple, remainder = divmod(candidate, row.key)
            if remainder or triple not in index:
                continue
            j = index[triple]
            if row.unique >> j & 1:
                assert candidate not in cells
                source = "S" if center_is_core else "C/2"
                cells[candidate] = (i, j, source, offsets)
    assert len(cells) == 65
    return cells


def summarize(name, law, observed):
    weight = sum(law)
    assert all(x >= 0 for x in law)
    expected = Fraction(sum(i*n for i, n in enumerate(law)), weight)
    upper = Fraction(sum(law[observed:]), weight)
    print(name, "observed, exact mean and upper tail as decimals", observed, float(expected), float(upper))


def compare(columns, rows, live):
    # S flags move together with every corresponding d on the same five-set.
    size = np.zeros(comb(len(VARIABLE), 5), dtype=np.uint8)
    kept = np.zeros_like(size)
    chosen = []
    source = unpack(row.unique for row in rows)
    for i, valid, ranks in family_ranks(columns, rows, source):
        size[ranks] += 1
        kept[ranks] += live[i, valid]
        for a, b in CORE:
            if i == a:
                chosen.append(int(ranks[valid[:b].sum()]))
    assert len(set(chosen)) == 6 and size[chosen].sum() == 51
    assert np.count_nonzero(size) == 868_875 and kept.sum() == live.sum()
    assert np.all(kept <= size)
    for label, groups in (("All S", np.flatnonzero(size)), ("Densest S", chosen)):
        passed = kept[groups]
        removed = size[groups]-passed
        mixed = (passed > 0) & (removed > 0)
        print(label, "groups, repeated, mixed, passes and exclusions in mixed, minimum errors",
              len(groups), np.count_nonzero(size[groups] > 1), mixed.sum(),
              passed[mixed].sum(), removed[mixed].sum(), np.minimum(passed, removed).sum())
    print("Densest S, group sizes and passes", sorted(zip(size[chosen].tolist(), kept[chosen].tolist())))
    core_law = np.array([1], dtype=object)
    for count, draws in Counter(map(int, size[chosen])).items():
        histogram = np.bincount(kept[size == count]).astype(object)
        assert draws in (1, 2)
        if draws == 2:
            # Ordered pairs, removing the diagonal for sampling without replacement.
            pairs = np.convolve(histogram, histogram)
            pairs[::2] -= histogram
            histogram = pairs
        core_law = np.convolve(core_law, histogram)
    core_hits = int(kept[chosen].sum())
    summarize("Core", core_law, core_hits)

    half_law = np.array([1], dtype=object)
    for d, draws in Counter(rows[i].d for i, _ in HALF).items():
        indices = [i for i, row in enumerate(rows) if row.d == d]
        successes = int(live[indices].sum())
        failed = int(source[indices].sum())-successes
        law = [comb(successes, k)*comb(failed, draws-k) for k in range(draws+1)]
        assert sum(law) == comb(successes+failed, draws)
        half_law = np.convolve(half_law, np.asarray(law, dtype=object))
    half_hits = sum(int(live[i, j]) for i, j in HALF)
    summarize("Half", half_law, half_hits)
    assert (core_hits, half_hits) == (36, 8)
    summarize("Both", np.convolve(core_law, half_law), core_hits+half_hits)


def save(path, cells, rows, first):
    with path.open("w", newline="") as data, ctx.workprec(160):
        writer = csv.writer(data, lineterminator="\n")
        writer.writerow(["candidate", "digits", "center", "prime_row_offsets", "d", "grid_row",
                         "grid_column", "screen_42_bits", "smallest_divisor"])
        for base, (i, j, source, offsets) in sorted(cells.items()):
            length = (arb(base).log()/arb(10).log()*(1 << 21)).floor().unique_fmpz()
            assert length is not None and length+1 >= 100_000_000
            state = "composite" if base in first else "unresolved"
            writer.writerow([f"{base}^2097152+1", length+1, source, " ".join(map(str, offsets)),
                             rows[i].d, i, j, state, first.get(base, "")])


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, help="Write the checked 65-candidate list.")
    args = parser.parse_args()
    ctx.threads = 1
    columns = axis()
    rows = select(columns)
    cells = verified_cells(columns, rows)
    core = {base for base, (_, _, source, _) in cells.items() if source == "S"}
    first = public_screen(core, set(cells)-core)
    masks = rebuild(columns, rows)
    masks[42], _ = advance(columns, rows, masks[41], 41)
    assert digest(masks[42]) == SCREEN42 and masks[42].sum() == 3_603_715
    for bits, live in masks.items():
        for base, (i, j, _, _) in cells.items():
            assert live[i, j] == (base not in first or first[base] > 1 << bits)
    compare(columns, rows, masks[42])
    if args.csv:
        save(args.csv, cells, rows, first)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all inventory checks")
    main()
