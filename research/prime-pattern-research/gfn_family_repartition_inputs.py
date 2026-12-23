"""Export a temporary rank-ordered combinatorial instance from the public GFN list."""

from argparse import ArgumentParser
from decimal import localcontext
from hashlib import sha256
from pathlib import Path

from flint import ctx
import numpy as np

from gfn_discovery_parity_grid import SIZE
from gfn_discovery_prefix42 import SIZE42, inventory
from gfn_family_key_coverage import PLAN


def write_axes(path, columns, rows):
    with path.open("x") as target:
        for row in rows:
            print(row.d, *row.pair, file=target)
        for _, triple in columns:
            print(*triple, file=target)


def write_records(path):
    with localcontext() as dec, ctx.workprec(224):
        dec.prec = 60
        columns, rows, cells, costs = inventory()
    assert np.all(costs[1:] >= costs[:-1])
    assert (PLAN.rank, SIZE42) == (3_418_894, 3_603_715)
    pairs = np.array([(r.d, *r.pair) for r in rows], dtype="<u2")
    triples = np.array([group for _, group in columns], dtype="<u2")
    records = np.empty((SIZE42, 6), dtype="<u2")
    chunk = 131_072
    for start in range(0, SIZE42, chunk):
        block = records[start:start+chunk]
        i, j = np.divmod(cells[start:start+chunk], SIZE)
        block[:, :3] = pairs[i]
        block[:, 3:] = triples[j]
        block[:, 1:].sort(axis=1)
        assert np.all(block[:, 1:-1] < block[:, 2:])
    for end in (PLAN.rank, SIZE42):
        print("Record count and digest", end, sha256(records[:end]).hexdigest())
    with path.open("xb") as target:
        records.tofile(target)
    write_axes(path.with_suffix(".axes"), columns, rows)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the inventory checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path, help="New binary file for the two certificate passes")
    ctx.threads = 1
    write_records(parser.parse_args().path)
