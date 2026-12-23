"""Masking bounds for the fixed 5,300-key, five-factor octet grid."""

from collections import defaultdict
from decimal import Decimal as D, localcontext
from fractions import Fraction
from hashlib import sha256
from math import comb
from random import Random

import numpy as np
from flint import arb, ctx, fmpz

import gfn_aligned_octet_quota as grid
from gfn_aligned_octet_axes import distinct
from gfn_aligned_octet_moment import fourth_ceiling


WINDOWS = 234_858_361_249
FIRST_K = WINDOWS * (1 << 22)
JOBS = {D(1): 1_600_003, D(".99"): 1_616_166}


def unpack(x, y, live):
    data = np.frombuffer(grid.packed(live, len(x)), dtype=np.uint8)
    matrix = np.unpackbits(data.reshape(len(y), -1), axis=1, bitorder="little")
    assert not matrix[:, len(x):].any()
    return matrix[:, :len(x)]


def private_cells(x, y, live):
    """Keep cells owned by the same pair in both orders. Audit by triple exchanges."""
    rows = [(v, pair, mask) for (v, pair), mask in zip(y, live, strict=True)]
    unique = distinct(x, reversed(rows))[::-1]
    assert x[0][0] > max(max(t) for _, t in x) * max(v for v, _ in y)
    neighbors = defaultdict(dict)
    for j, (_, (a, b)) in enumerate(y):
        neighbors[a][b] = neighbors[b][a] = 1 << j
    faces = defaultdict(list)
    for _, triple in x:
        for i, a in enumerate(triple):
            faces[triple[:i] + triple[i + 1:]].append(a)

    def transpose(masks):
        packed = np.packbits(unpack(x, y, masks).T, axis=1, bitorder="little")
        return [int.from_bytes(row, "little") for row in packed]

    original, checked = transpose(live), transpose(unique)
    for j, (_, triple) in enumerate(x):
        repeat = 0
        for i, a in enumerate(triple):
            face = triple[:i] + triple[i + 1:]
            for b in faces[face]:
                if a != b:
                    repeat |= sum(bit for c, bit in neighbors[b].items() if c in neighbors[a])
        assert original[j] & ~repeat == checked[j]
    return unique


def degrees(x, y, live):
    """Cross-check unpacked sums with bit-sliced addition of the live row masks."""
    matrix = unpack(x, y, live)
    columns = matrix.sum(axis=0, dtype=np.int64)
    rows = matrix.sum(axis=1, dtype=np.int64)
    assert rows.tolist() == [mask.bit_count() for mask in live]
    planes = [0] * len(live).bit_length()
    for mask in live:
        for i, plane in enumerate(planes):
            planes[i], mask = plane ^ mask, plane & mask
        assert mask == 0
    check = [sum((v >> j & 1) << i for i, v in enumerate(planes)) for j in range(len(x))]
    assert check == columns.tolist()
    assert columns.sum() == rows.sum()
    print("Edges, degree extrema X and Y", rows.sum(), columns.min(), columns.max(),
          rows.min(), rows.max())
    return columns, rows


def prefix(values):
    return np.concatenate(([0], np.cumsum(np.sort(values), dtype=np.int64)))


def check_density(cx, cy):
    """Bound all remaining sizes by deletion costs, with an attaining one-row cut."""
    nx, ny = len(cx) - 1, len(cy) - 1
    live = grid.LIVE
    keys = nx + ny
    candidate = live - int(cy[1])
    assert cx[-1] == cy[-1] <= live and keys * live < 1 << 63
    b = np.arange(1, ny + 1, dtype=np.int64)
    deleted_y = cy[ny - b]
    equal = []
    for a in range(1, nx + 1):
        deleted_x = cx[nx - a]
        edges = np.minimum(a * b, live - np.maximum(deleted_x, deleted_y))
        overlap = (nx - a) * (ny - b)
        edges = np.minimum(edges, live - deleted_x - deleted_y + overlap)
        diff = edges * (keys - 1) - candidate * (a + b)
        assert diff.max() <= 0
        equal.extend((a, int(v)) for v in b[diff == 0])
    assert equal == [(nx, ny - 1)]
    savings = 1 - Fraction(live * (keys - 1), keys * candidate)
    print("Size pairs, attaining sizes, density, saving fraction", nx * ny, equal,
          Fraction(candidate, keys - 1), savings)
    return savings


def upper_keys(cx, cy, lost):
    """Necessary degree bound on total keys saved when at most lost cells are omitted."""
    ix = int(np.searchsorted(cx, lost, side="right"))
    iy = int(np.searchsorted(cy, lost, side="right"))
    return max(i + j for i in range(ix) for j in range(iy)
               if cx[i] + cy[j] - i * j <= lost)


def mean_lower(lost):
    mass = arb(51 * 79584 * 1024) / (2**22 * 1023)
    kept = grid.LIVE - lost
    return kept * (-mass * grid.LIVE / kept).exp()


def omission_limit(jobs, allowed=None):
    def fits(lost):
        slack = mean_lower(lost) - jobs
        if allowed is None:
            return slack >= 0
        kept = grid.LIVE - lost
        moment = arb(kept) * (3 * kept + 1) / 16 + arb(4652 * kept**2) / (2 * 1023**2)
        return 27 * moment <= 256 * allowed * slack**3

    lo, hi = 0, grid.LIVE - jobs
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if fits(mid):
            lo = mid
        else:
            hi = mid
    assert fits(lo) and not fits(lo + 1)
    return lo


def allowed_shortage(jobs, density, bits):
    p = grid.PROBABILITY * density * bits
    starts = grid.RECOVERY.capacities(jobs, grid.RECOVERY.MASS)[0] + 5000
    full, _ = grid.RECOVERY.delivery(jobs, p, D(1), 1 - (1 - p)**jobs,
                                     grid.RECOVERY.MASS, (starts, starts), grid.INFLATION)
    allowed = jobs * (1 - (grid.TARGETS[density][0] + grid.DEBIT) / full)
    print("Allowed shortage", round(allowed, 11))
    return arb(str(allowed))


def tile_score(lost, bits):
    mu = D(int((100 * mean_lower(lost)).floor().unique_fmpz())) / 100
    moment = fourth_ceiling(grid.LIVE - lost)
    for density, jobs in JOBS.items():
        if mu <= jobs:
            print("Lost, mean, density, insufficient mean certificate", lost, mu, density)
            continue
        slack = Fraction(mu) - jobs
        bound = 27 * moment / (256 * slack**3)
        missing = D(bound.numerator) / bound.denominator
        fill = 1 - missing / jobs
        p = grid.PROBABILITY * density * bits
        gross = fill * (1 - (1 - p)**jobs)
        starts = grid.RECOVERY.capacities(jobs, grid.RECOVERY.MASS)[0] + 5000
        result, _ = grid.RECOVERY.delivery(jobs, p, fill, gross, grid.RECOVERY.MASS,
                                          (starts, starts), grid.INFLATION)
        score = result - grid.DEBIT
        print("Lost, mean, density, shortage, score, clears target", lost, mu, density,
              round(missing, 9), round(score, 14), score >= grid.TARGETS[density][0])


def isolated_bound(values, weight):
    """Independent fair signs only. A pivot on one fixed field leaves r-1 free bits."""
    ranks = []
    for degree in values:
        rank = 1
        while sum(comb(rank - 1, i) for i in range(weight + 1)) < degree:
            rank += 1
        ranks.append(rank)
    expected = sum(Fraction(1, 1 << r) for r in ranks)
    print("Neighbor weight, minimum rank, expected isolated upper", weight,
          min(ranks), expected, float(expected))


def actual_signs(x, y, live, unique):
    """Count isolated keys at actual progression primes, holding the shallow mask fixed."""
    rng = Random(20261221992)
    fields = {p for _, group in x + y for p in group}
    ks = []
    proposals = hits = minimum = 0
    while len(ks) < 128:
        k = rng.randrange(FIRST_K // 2, FIRST_K)
        q = 1 + (k << 22)
        proposals += 1
        if not fmpz(q).is_prime():
            continue
        negative = {p: pow(q, (p - 1) // 2, p) == p - 1 for p in fields}
        neg_x = sum(1 << i for i, (_, (a, b, c)) in enumerate(x)
                    if negative[a] ^ negative[b] ^ negative[c])
        used_x = private_x = 0
        active = 0
        for j, (_, (a, b)) in enumerate(y):
            need_negative = bool(k & 1) ^ negative[a] ^ negative[b]
            valid = live[j] & (neg_x if need_negative else ~neg_x)
            assert valid
            required = valid & unique[j]
            assert required
            private_x |= required
            active += valid.bit_count()
            used_x |= valid
            if j == len(ks):
                i = (valid & -valid).bit_length() - 1
                sign = pow(512 * x[i][0] * y[j][0], (q - 1) // 2, q)
                assert sign == (q - 1 if k & 1 else 1)
        assert used_x == private_x == (1 << len(x)) - 1
        hits += active
        minimum = min(minimum, active) if ks else active
        ks.append(k)
    digest = sha256(b"".join(k.to_bytes(8, "little") for k in ks)).hexdigest()
    print("Proposals, primes, compatible cells total and minimum, digest", proposals,
          len(ks), hits, minimum, digest)


def controls():
    # One compatible side only. Raw exposure and sign-qualified exposure differ.
    full = [(i, j) for i in range(2) for j in range(2)]
    signs_x, signs_y = (1, 1), (1, -1)
    compatible = [(i, j) for i, j in full if signs_x[i] * signs_y[j] == 1]
    assert compatible == [(0, 0), (1, 0)]
    # Small graphs, every choice of omitted vertices on both sides.
    count = 0
    for mask in range(1 << 9):
        edges = [(i, j) for i in range(3) for j in range(3) if mask >> (3 * i + j) & 1]
        cx = prefix([sum(i == v for i, _ in edges) for v in range(3)])
        cy = prefix([sum(j == v for _, j in edges) for v in range(3)])
        for omitted in range(1 << 6):
            a = (omitted & 7).bit_count()
            b = (omitted >> 3).bit_count()
            lost = sum(bool(omitted & ((1 << i) | (1 << (j + 3)))) for i, j in edges)
            assert lost >= max(cx[a], cy[b], cx[a] + cy[b] - a * b)
            count += 1
    print("Deletion checks", count)


def study():
    controls()
    x, y, live, _, _ = grid.population()
    dx, dy = degrees(x, y, live)
    unique = private_cells(x, y, live)
    ux, uy = degrees(x, y, unique)
    assert dx.sum() == grid.LIVE and ux.sum() == 3_773_997
    cx, cy = prefix(dx), prefix(dy)
    px, py = prefix(ux), prefix(uy)
    assert np.argmin(dy) == np.argmin(uy) and dy.min() == uy.min()
    savings = check_density(cx, cy)
    assert savings == check_density(px, py)
    late = D(".62") * (WINDOWS - (1 << 26)) * grid.FEE / grid.YEAR
    bits = 44 + D(WINDOWS).ln() / D(2).ln()
    assert grid.DEPTH <= bits < grid.DEPTH + D("1e-10")
    print("Linear late charge, density ceiling", round(late, 9),
          round(late * savings.numerator / savings.denominator, 10))
    for density, jobs in JOBS.items():
        allowed = allowed_shortage(jobs, density, bits)
        for loss in (None, allowed):
            lost = omission_limit(jobs, loss)
            assert loss is None or omission_limit(jobs, loss - arb("1e-12")) == lost
            assert loss is None or omission_limit(jobs, loss + arb("1e-12")) == lost
            fixed = upper_keys(cx, cy, lost)
            flexible = upper_keys(px, py, lost)
            print("Density, omitted cells, fixed and flexible keys, flexible linear years",
                  density, lost, fixed, flexible, round(late * flexible / (len(x) + len(y)), 8))
    for values in (cx, cy):
        tile = (len(values) - 1) % 32
        print("First output issue, keys and linear years", tile,
              round(late * tile / (len(x) + len(y)), 8))
        tile_score(int(values[tile]), bits)
    print("One output or arithmetic issue, linear years", round(late / 166, 8),
          round(late / 292, 8))
    isolated_bound(dx, 2)
    isolated_bound(dy, 3)
    actual_signs(x, y, live, unique)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the mask and arithmetic checks")
    with ctx.workprec(160), localcontext() as context:
        context.prec = 60
        study()
