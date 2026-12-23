"""Verify the public prefix covers under reindexing and positive integer splits."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path

from flint import ctx, fmpz
import numpy as np

from gfn_discovery_parity_grid import SIZE, VARIABLE, axis, select


PREFIX = 3_418_894
TOTAL = 3_603_715
ORDER = "549197ac2cb4168e067531d3a58cd11f990bc6b5581ecf2963b9418248ca378b"
RECORDS = "7c6f842d7df90e9a85b52c13fb00b14f83c5429354f71f489bda2cff817a309f"
EXPECTED = {PREFIX: [3_112_028, 298_210, 8570, 86], TOTAL: [3_288_344, 306_584, 8701, 86]}
CHUNK = 131_072
UNIT = 1 << 46
CERT_UNIT = 1 << 40
CAP = CERT_UNIT-CERT_UNIT//1024
FIELDS = range(len(VARIABLE))
PAIRS = list(combinations(FIELDS, 2))
TRIPLES = list(combinations(FIELDS, 3))
MULTIPLIERS = [d for d in range(458, 639, 2) if d % 3]


def lookup(groups, width):
    table = np.full((len(FIELDS),)*width, -1, dtype=np.int32)
    table[tuple(np.asarray(groups).T)] = np.arange(len(groups), dtype=np.int32)
    return table


PAIR = lookup(PAIRS, 2)
TRIPLE = lookup(TRIPLES, 3)
ROW_OFFSET = np.full(max(MULTIPLIERS)+1, -1, dtype=np.int32)
ROW_OFFSET[MULTIPLIERS] = np.arange(len(MULTIPLIERS))*len(PAIRS)


def native():
    """Map every legal axis label to its native index, or -1 if absent."""
    columns = axis()
    rows = select(columns)
    row = np.full(len(MULTIPLIERS)*len(PAIRS), -1, dtype=np.int32)
    col = np.full(len(TRIPLES), -1, dtype=np.int32)
    for i, r in enumerate(rows):
        row[ROW_OFFSET[r.d]+PAIR[r.pair]] = i
    for j, (_, group) in enumerate(columns):
        col[TRIPLE[group]] = j
    assert np.count_nonzero(row >= 0) == np.count_nonzero(col >= 0) == SIZE
    return row, col


def splits(records):
    fields = np.ascontiguousarray(records.T, dtype=np.int32)
    offset = ROW_OFFSET[fields[0]]
    assert offset.min() >= 0
    assert fields[-1].max() < len(FIELDS) and (fields[1:-1] < fields[2:]).all()
    for i, j in combinations(range(1, 6), 2):
        a, b, c = (k for k in range(1, 6) if k != i and k != j)
        yield offset+PAIR[fields[i], fields[j]], TRIPLE[fields[a], fields[b], fields[c]]


def owners(records, row, col):
    """The first row presenting a base owns it in the original greedy grid."""
    owner = np.full(TOTAL, SIZE*SIZE, dtype="<i4")
    count = np.zeros(TOTAL, dtype=np.uint8)
    first = np.full(SIZE, TOTAL, dtype=np.int32)
    for start in range(0, TOTAL, CHUNK):
        chunk = records[start:start+CHUNK]
        indices = start+np.arange(len(chunk), dtype=np.int32)
        best = owner[start:start+len(chunk)]
        multiplicity = count[start:start+len(chunk)]
        for rid, cid in splits(chunk):
            i, j = row[rid], col[cid]
            good = (i >= 0) & (j >= 0)
            multiplicity += good
            np.minimum(best, i*SIZE+j, where=good, out=best)
            np.minimum.at(first, i[good], indices[good])
    assert count.min() >= 1 and owner.max() < SIZE*SIZE
    assert len(np.unique(owner)) == TOTAL and sha256(owner).hexdigest() == ORDER
    for cutoff, expected in EXPECTED.items():
        assert np.bincount(count[:cutoff])[1:].tolist() == expected
        print("Cut, multiplicities, total presentations", cutoff, expected, count[:cutoff].sum())
    return owner, count == 1, first


def budgets(degree):
    """Charge reciprocal degree rounded upward by less than one fixed-point unit."""
    positive = degree > 0
    weights = np.zeros_like(degree, dtype=np.int64)
    weights[positive] = (UNIT+degree[positive]-1)//degree[positive]
    assert (weights[positive]*degree[positive] >= UNIT).all()
    return weights


def describe(name, loads, row_side, scale=UNIT):
    index = int(loads.argmax())
    if row_side:
        d, pair = divmod(index, len(PAIRS))
        label = (MULTIPLIERS[d], *PAIRS[pair])
    else:
        label = TRIPLES[index]
    # Compare to the floor of the threshold so even one excess unit counts.
    tails = {p: int(np.count_nonzero(loads > p*scale//100))
             for p in (50, 75, 90, 95, 99, 100, 110, 125, 150, 200)}
    peak = int(loads[index])
    print(name, "nonzero, peak units, peak, label, >percent", np.count_nonzero(loads),
          peak, peak/scale, label, tails)


def colex(groups):
    """Read the certificate's last-coordinate-first order into our lexicographic table."""
    order = np.lexsort(np.asarray(groups).T)
    ranks = np.empty_like(order)
    ranks[order] = np.arange(len(groups))
    return ranks


def certificate(path, only, row, col):
    end = len(row)+len(col)
    assert path.stat().st_size == 4*(end+len(only))
    words = np.memmap(path, dtype="<u4", mode="r")
    print("Certificate, SHA-256", path.name, sha256(words).hexdigest())
    pairs = words[:len(row)].reshape(len(MULTIPLIERS), len(PAIRS))
    x = pairs[:, colex(PAIRS)].ravel().astype(np.int64)
    y = words[len(row):end][colex(TRIPLES)].astype(np.int64)
    for pref, native_slots in ((x, row), (y, col)):
        # Empty native rows still get zero preference in this certificate.
        assert pref.max() <= 1 << 24 and np.array_equal(pref == 0, native_slots >= 0)
    h = words[end:]
    assert h.max() <= 1 << 28 and np.array_equal(h > 0, only)
    return x, y, h


def denominators(vertices, degree, positive_h):
    sums = np.zeros(SIZE, dtype=np.int64)
    np.add.at(sums, vertices, positive_h)
    assert np.array_equal(sums > 0, degree > 0)
    assert degree.max() <= SIZE and sums.max() <= SIZE*(1 << 28) < CERT_UNIT
    return sums


def ceil_share(h, total):
    """Exact ceil(2^40 h / total) via two base-2^20 digits, all below 2^61."""
    assert np.all((0 < h) & (h <= total))
    quotient, residue = np.divmod(h << 20, total)
    return (quotient << 20) + ((residue << 20)+total-1)//total


def connected(cells, row_degree, col_degree):
    """Check reachability in the bipartite graph of private presentations."""
    edges = np.zeros((SIZE, SIZE), dtype=bool)
    edges.flat[cells] = True
    assert np.array_equal(edges.sum(axis=1), row_degree)
    assert np.array_equal(edges.sum(axis=0), col_degree)
    found_rows = np.zeros(SIZE, dtype=bool)
    found_cols = np.zeros(SIZE, dtype=bool)
    found_rows[row_degree.argmax()] = True
    while True:
        new_cols = edges[found_rows].any(axis=0) & ~found_cols
        if not new_cols.any():
            break
        found_cols |= new_cols
        found_rows |= edges[:, new_cols].any(axis=1)
    reached = int(found_rows.sum()+found_cols.sum())
    print("Private graph reached vertices", reached)
    assert np.array_equal(found_rows, row_degree > 0) and found_cols.all()


def chunks(records, only, values):
    """Match packed private weights to the corresponding ordered records."""
    offset = 0
    for start in range(0, len(records), CHUNK):
        chunk = records[start:start+CHUNK][only[start:start+CHUNK]]
        if len(chunk):
            stop = offset+len(chunk)
            yield chunk, values[offset:stop]
            offset = stop
    assert offset == len(values)


def large_sets(records, only, weights):
    """Every split with at least four fields on one side can pay entirely there."""
    ranks = np.array([[comb(i, j) for i in FIELDS] for j in range(1, 6)], dtype=np.int32)
    for width in (4, 5):
        sums = np.zeros(comb(len(FIELDS), width), dtype=np.int64)
        for chunk, mass in chunks(records, only, weights):
            fields = np.ascontiguousarray(chunk[:, 1:].T, dtype=np.int32)
            for group in combinations(range(5), width):
                keys = sum(ranks[j, fields[k]] for j, k in enumerate(group))
                np.add.at(sums, keys, mass)
        assert sums.sum() == comb(5, width)*weights.sum()
        print("Fields, occupied sets, peak units, peak", width, np.count_nonzero(sums),
              sums.max(), sums.max()/CERT_UNIT)
        assert sums.max() < CERT_UNIT


def scaled_triples(all_mass, col_mass):
    """Upper load per (b,T) and the list of over-cap moves for each (d,T)."""
    by_b = defaultdict(list)
    first_b = {}
    for i, d in enumerate(MULTIPLIERS):
        for b in range(1, d+1):
            if d % b == 0:
                a = d//b
                by_b[b].append((i, a))
                if b >= 4:
                    first_b[a] = min(b, first_b.get(a, b))
    # The two copies have disjoint pair multipliers and no overlap with a below.
    assert 3 not in by_b and max(first_b) <= 159
    assert [a for _, a in by_b.pop(1)] == MULTIPLIERS
    assert [a for _, a in by_b.pop(2)] == [d//2 for d in MULTIPLIERS]
    assert max(first_b) < min(MULTIPLIERS)//2 and max(MULTIPLIERS)//2 < min(MULTIPLIERS)
    assert np.all(col_mass <= all_mass)
    # Even all ten presentations combined fit safely through the scaling.
    assert 15*int(all_mass.sum()) < 2**63
    over = 0
    highest = 0
    moves = defaultdict(list)
    for b, rows in by_b.items():
        load = np.zeros(len(TRIPLES), dtype=np.int64)
        for i, a in rows:
            load += all_mass[i]
            if b == first_b[a]:
                load -= 15*(all_mass[i]-col_mass[i])//16
        highest = max(highest, int(load.max()))
        for t in np.flatnonzero(load > CAP).tolist():
            over += 1
            for i, a in rows:
                if all_mass[i, t]:
                    moves[i*len(TRIPLES)+t].append((a, int(load[t])))
    print("Triple scales >=4, peak R, over cap, affected (d,T)", len(by_b), highest, over, len(moves))
    return first_b, moves


def scaled_pairs(records, only, weights, pair_budget, all_mass, first_b, moves):
    """Bound each exceptional return separately with arbitrary precision integers."""
    affected = np.zeros(all_mass.size, dtype=bool)
    affected[list(moves)] = True
    expected = sum(int(all_mass.flat[k])*len(v) for k, v in moves.items())
    extra = [0]*((max(first_b)+1)*len(PAIRS))
    terms = 0
    moved = 0
    for chunk, mass in chunks(records, only, weights):
        for rid, cid in splits(chunk):
            indices = (rid//len(PAIRS))*len(TRIPLES)+cid
            hit = affected[indices]
            for k, r, w in zip(indices[hit].tolist(), rid[hit].tolist(), mass[hit].tolist(), strict=True):
                for a, load in moves[k]:
                    extra[a*len(PAIRS)+r%len(PAIRS)] += (w*(load-CAP)+load-1)//load
                    terms += 1
                    moved += w
    assert moved == expected and max(extra) < CERT_UNIT//16
    index = extra.index(max(extra))
    a, p = divmod(index, len(PAIRS))
    print("Returned terms, maximum units, label", terms, extra[index], (a, *PAIRS[p]))
    # Include any rounding excess of the nominally unit native charges.
    addition = np.asarray(extra, dtype=np.int64).reshape(-1, len(PAIRS))
    peak = max(int((15*pair_budget[MULTIPLIERS.index(a*b)]+16*addition[a]).max())
               for a, b in first_b.items())
    print("Small pair scales, maximum in sixteenths, ratio", len(first_b), peak, peak/(16*CERT_UNIT))
    assert peak < 16*CERT_UNIT


def verify_certificate(path, records, cells, only, row, col, row_degree, col_degree):
    connected(cells, row_degree, col_degree)
    x, y, h = certificate(path, only, row, col)
    weights = h[only].astype(np.int64)
    rows = denominators(cells//SIZE, row_degree, weights)
    columns = denominators(cells%SIZE, col_degree, weights)
    row_spent = np.zeros_like(rows)
    col_spent = np.zeros_like(columns)
    row_load = np.zeros_like(x)
    col_load = np.zeros_like(y)
    all_mass = np.zeros((len(MULTIPLIERS), len(TRIPLES)), dtype=np.int64)
    col_mass = np.zeros_like(all_mass)
    categories = np.zeros(4, dtype=np.int64)
    assert 10*(2*SIZE*CERT_UNIT+2*len(cells)) < 2**63
    offset = 0
    for chunk, hi in chunks(records, only, weights):
        stop = offset+len(chunk)
        current = cells[offset:stop]
        offset = stop
        i, j = np.divmod(current, SIZE)
        a = ceil_share(hi, rows[i])
        b = ceil_share(hi, columns[j])
        np.add.at(row_spent, i, a)
        np.add.at(col_spent, j, b)
        mass = a+b
        assert mass.max() <= 2*CERT_UNIT
        # The h denominators are complete. Reuse each consumed slice for W.
        hi[:] = mass
        multiplier = ROW_OFFSET[chunk[:, 0]]//len(PAIRS)
        original = np.zeros(len(current), dtype=np.uint8)
        for rid, cid in splits(chunk):
            p, r = x[rid], y[cid]
            categories += np.bincount(2*(p == 0)+(r == 0), minlength=4)
            denominator = p+r
            old = denominator == 0
            assert np.all(row[rid[old]]*SIZE+col[cid[old]] == current[old])
            original += old
            # For a native occurrence p = 0 here, so the row gets zero.
            denominator[old] = 1
            # mass*p could exceed 64 bits. The remainder product is below
            # 2^49 and the first term is bounded by mass itself.
            whole, rem = np.divmod(mass, denominator)
            part = whole*p+(rem*p)//denominator
            rest = mass-part
            rest[old] = 0
            np.add.at(row_load, rid, part)
            np.add.at(col_load, cid, rest)
            # The scaled copies also need the original split's column share.
            rest[old] = b[old]
            np.add.at(all_mass, (multiplier, cid), mass)
            np.add.at(col_mass, (multiplier, cid), rest)
        assert np.all(original == 1)
    assert offset == len(cells) == categories[3] and categories.sum() == 10*offset
    for name, degree, spent in (("Row", row_degree, row_spent), ("Column", col_degree, col_spent)):
        excess = spent-CERT_UNIT*(degree > 0)
        assert (excess >= 0).all() and (excess < np.maximum(1, degree)).all()
        print(name, "native total, min/max excess units", spent.sum(), excess.min(), excess.max())
    assert 9*(row_spent.sum()+col_spent.sum()) == row_load.sum()+col_load.sum()
    assert not np.any(row_load[row >= 0]) and not np.any(col_load[col >= 0])
    print("Both new, row only new, column only new, original", categories.tolist())
    describe("Certificate row", row_load, True, CERT_UNIT)
    describe("Certificate column", col_load, False, CERT_UNIT)
    assert max(row_load.max(), col_load.max()) < CERT_UNIT
    row_load[row >= 0] = row_spent[row[row >= 0]]
    col_load[col >= 0] = col_spent[col[col >= 0]]
    pair_budget = row_load.reshape(len(MULTIPLIERS), len(PAIRS))
    assert np.array_equal(col_mass.sum(axis=0), col_load)
    assert np.array_equal(all_mass.sum(axis=1)-col_mass.sum(axis=1), pair_budget.sum(axis=1))
    assert all_mass.sum() == 10*weights.sum()
    # Large field primes exceed every small multiplier, so cardinality and
    # choice of fields are intrinsic to each positive integer label.
    assert len(set(VARIABLE)) == 58 and min(VARIABLE) > max(MULTIPLIERS)
    assert all(fmpz(q).is_prime() for q in VARIABLE)
    large_sets(records, only, weights)
    first_b, moves = scaled_triples(all_mass, col_mass)
    scaled_pairs(records, only, weights, pair_budget, all_mass, first_b, moves)


def verify(records, owner, private, first, row, col, certificates):
    cutoff = len(records)
    only = private[:cutoff]
    cells = owner[:cutoff][only]
    row_degree = np.bincount(cells//SIZE, minlength=SIZE)
    col_degree = np.bincount(cells%SIZE, minlength=SIZE)
    # Optional rows have no presentation, even of multiply presented records.
    assert np.array_equal(first < cutoff, row_degree > 0)
    assert (col_degree > 0).all()
    print("Cut, private edges", cutoff, len(cells))
    for side, degree in (("rows", row_degree), ("columns", col_degree)):
        positive = degree[degree > 0]
        print(side, "essential, min positive, max, empty", len(positive),
              positive.min(), positive.max(), np.flatnonzero(degree == 0).tolist())
    if certificates is not None:
        path = certificates/("prefix.bin" if cutoff == PREFIX else "full.bin")
        verify_certificate(path, records, cells, only, row, col, row_degree, col_degree)
        return
    active_row = row >= 0
    active_row[active_row] = row_degree[row[active_row]] > 0
    active_col = col >= 0
    row_cost, col_cost = budgets(row_degree), budgets(col_degree)
    # Total mass at each endpoint is < UNIT + its degree. Nine alternatives
    # per private record bound all sums below the signed int64 limit.
    assert 9*(2*SIZE*UNIT+2*len(cells)) < 2**63
    forced_row = np.zeros(len(row), dtype=np.int64)
    forced_col = np.zeros(len(col), dtype=np.int64)
    flexible_row = np.zeros_like(forced_row)
    categories = np.zeros(4, dtype=np.int64)
    total_mass = 0
    for start in range(0, cutoff, CHUNK):
        selected = only[start:start+CHUNK]
        current = owner[start:start+len(selected)][selected]
        mass = row_cost[current//SIZE]+col_cost[current%SIZE]
        total_mass += int(mass.sum())
        for rid, cid in splits(records[start:start+CHUNK][selected]):
            r, c = active_row[rid], active_col[cid]
            categories += np.bincount(2*r+c, minlength=4)
            # A single missing endpoint bears the full charge. With both
            # missing, assign this presentation to the new row.
            missing_row = ~r & c
            missing_col = r & ~c
            flexible = ~r & ~c
            np.add.at(forced_row, rid[missing_row], mass[missing_row])
            np.add.at(forced_col, cid[missing_col], mass[missing_col])
            np.add.at(flexible_row, rid[flexible], mass[flexible])
    assert categories[3] == len(cells) and categories.sum() == 10*len(cells)
    assert 9*total_mass == forced_row.sum()+forced_col.sum()+flexible_row.sum()
    assert not np.any((forced_row+flexible_row)[active_row]) and not np.any(forced_col[active_col])
    print("Both new, row only new, column only new, original", categories.tolist())
    describe("Forced row", forced_row, True)
    describe("Assigned row", forced_row+flexible_row, True)
    describe("Forced and assigned column", forced_col, False)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("--certificates", type=Path, help="Directory containing prefix.bin and full.bin")
    args = parser.parse_args()
    ctx.threads = 1
    assert args.records.stat().st_size == TOTAL*6*2
    records = np.memmap(args.records, dtype="<u2", mode="r", shape=(TOTAL, 6))
    fingerprint = sha256(records).hexdigest()
    assert fingerprint == RECORDS
    print("Records SHA-256, scale", fingerprint,
          CERT_UNIT if args.certificates is not None else UNIT)
    row, col = native()
    owner, private, first = owners(records, row, col)
    for cutoff in (PREFIX, TOTAL):
        verify(records[:cutoff], owner, private, first, row, col, args.certificates)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable certificate checks")
    main()
