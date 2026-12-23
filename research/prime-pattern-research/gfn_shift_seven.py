"""Construct the shift-seven and shift-four prime panels and certify cell supply."""

from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from hashlib import sha256
from math import prod
from time import monotonic

from flint import fmpz
import gmpy2 as mp
import numpy as np

import gfn_shift_four as four
from gfn_class_screen import first_strikes
from gfn_shift_four import budget, carry, grid
from structure import primes_through, progression_primes


SIZE = 3_290
TOTAL = 3_600_000
BIN = 100_004
ALPHA = D(".466")
SUPPLY_CEILING = D(".478471")  # Upper rounding of the sample's certified floor.
MASK = 6
FIXTURES = (6_512_068_685, 6_512_586_752)
PRIORITIES = {
    4: "01035f88ed03c770d0bf0a295f5ae5948cdd801f84b2de552d1cc7ea52ed5d2f",
    7: "4962251befba4bc81708d1f64f338f319f4daf2cadbcb56428976f657b167062",
}


@dataclass(frozen=True)
class Cell:
    size: int
    shift: int
    width: int


def axis(lo, hi):
    values, factors = [], []
    for value in range(lo, hi+1):
        if value % 3 == 0 or value % 128 == 0:
            continue
        row = tuple(int(p) for p, e in fmpz(value).factor() for _ in range(e))
        if row[-1] <= 4000:
            assert len(row) >= 2 and prod(row) == value
            values.append(value)
            factors.append(row)
    assert len(values) == SIZE
    print("Axis", lo, hi, len(values), grid.digest(values))
    return values, factors


def candidates(x, y):
    # Sort clipped chunks together, then remove equal products and odd powers.
    lo, hi = carry.LOW >> 7, carry.HIGH >> 7
    assert hi < 5**15 and (max(x)*max(y) << 7) < 1 << 40 and max(y) << 7 < 1 << 24
    pieces = []
    for part in np.array_split(np.asarray(x, dtype="<u8"), 16):
        products = np.multiply.outer(part, np.asarray(y, dtype="<u8")).ravel()
        pieces.append(products[(products >= lo) & (products <= hi)])
    d = np.concatenate(pieces)
    del pieces, products
    d.sort()
    assert len(d) == 6_935_175
    d = d[np.r_[True, d[1:] != d[:-1]]]
    assert len(d) == 5_809_030
    print("Distinct", len(d), grid.digest(d))
    keep = np.ones(len(d), dtype=bool)
    for shift in range(13):
        for power in primes_through(14):
            first = int(mp.iroot((lo-1) >> shift, power)[0])+1
            last = int(mp.iroot(hi >> shift, power)[0])
            values = np.arange(first | 1, last+1, 2, dtype="<u8")**power << shift
            idx = np.minimum(d.searchsorted(values), len(d)-1)
            keep[idx[d[idx] == values]] = False
    print("Unresolved nonprimitive", np.count_nonzero(~keep))
    return d[keep]


def census():
    left = axis(85466, 94001)
    right = axis(71654, 80012)
    assert 2*SIZE <= budget.screen.AXES and SIZE**2 <= budget.screen.lookup.PAIRS
    base, _, batches = four.high_checks(left, right, shift=7, use_pairs=True)
    assert (base, batches) == (21466, 5)
    x, y = left[0], right[0]
    eligible = candidates(x, y)
    print("Eligible", len(eligible), grid.digest(eligible))
    primes = progression_primes(2*grid.L, 1 << 40)
    assert primes[23] < 1 << 32 < primes[24]
    first, hits = first_strikes(eligible, primes, x, y, shift_seven=True)
    first_digest = sha256(first.tobytes()).hexdigest()
    assert first_digest == "401e6b85de2d6ba44b3b228e5be877f6f946237716ac3d78dbc33e6432c56888"
    print("Pair hits, first k", hits, first_digest)
    for bits in (32, 40):
        live = eligible[(first == 0) | (first >= 1 << (bits-24))]
        print("Survived", bits, len(live), grid.digest(live))
    assert len(live) == 4_031_170
    assert grid.digest(live) == "345a405122f114b7fa21cac68feb203918e2be603c84efdd40464ee19b8dcb76"
    return live


def boundaries(shift):
    """Last D with width discount at least j bins, certified by directed logs."""
    length = budget.order.length
    cuts = []
    for j in range(1, 10):
        limit = carry.HEIGHT-j*BIN
        with mp.context(precision=128):
            end = int(mp.floor(mp.exp2(mp.mpfr(limit)/grid.L-shift)))
        assert length(end << shift) < limit <= length((end+1) << shift)
        cuts.append(end)
    assert budget.height.SPAN < 10*BIN and cuts == sorted(cuts, reverse=True)
    return np.array(cuts[::-1], dtype="<u8")


def split(live, shift):
    assert live.dtype == np.dtype("<u8") and np.all(live[1:] > live[:-1])
    widths = (9-boundaries(shift).searchsorted(live)).astype(np.uint8)
    extra = np.minimum(np.bitwise_count((live & -live)-1), MASK)
    # Stable sorting keeps the smaller D first in each tied priority band.
    score = 2*widths+3*extra
    idx = np.argsort(36-score, kind="stable")[:TOTAL]
    selected = live[idx]
    digest = grid.digest(selected)
    assert digest == PRIORITIES[shift]
    print("Priority list", shift, digest, "minimum score", score[idx[-1]])
    codes = 10*extra[idx]+widths[idx]
    cells = {}
    for code in np.unique(codes):
        a, w = divmod(int(code), 10)
        group = selected[codes == code]
        assert np.all(group[1:] > group[:-1])
        cells[a, w] = group
    assert sum(map(len, cells.values())) == TOTAL
    if shift == 7:
        for d, a in zip(FIXTURES, (0, 12), strict=True):
            assert d & -d == 1 << a and d in cells[min(a, MASK), 9]
    return cells


def signs(groups, positions, seed):
    """A half-size nonnegative test factor for each of the fixed cells."""
    ranks = np.random.default_rng(seed)
    checksum = sha256()
    smallest = None
    stats = []
    for key, group in groups.items():
        idx = ranks.integers(0, len(group), (len(positions), 16), dtype="<u4")
        checksum.update(idx.tobytes())
        counts = []
        for k, row in zip(positions, group[idx].tolist(), strict=True):
            q, sign = (k << 24)+1, 1-2*(k & 1)
            counts.append(sum(mp.jacobi(d, q) == sign for d in row))
        # x = (.521 - count/16)/2.  Sum x-x^2 exactly.
        bound = sum((4168-500*c)*(11832+500*c) for c in counts)
        stats.append((key, len(group), sum(counts), sum(c*c for c in counts)))
        if smallest is None or bound < smallest[0]:
            smallest = bound, key
    print("Rank digest, moment digest", checksum.hexdigest(),
          sha256(repr(stats).encode()).hexdigest())
    print("Minimum log lower", smallest[0]/16000**2, "at", smallest[1])
    assert smallest[0] >= 31*16000**2


def panel(shift, positions):
    if shift == 7:
        live = census()
    else:
        assert shift == 4
        left, _ = four.axis(237377, 247389)
        right, _ = four.axis(219468, 228725)
        live = four.census(left, right)
    groups = split(live, shift)
    del live
    print("Cell counts for shift", shift)
    for a in range(MASK+1):
        print(a, *(len(groups.get((a, w), ())) for w in range(10)))
    signs(groups, positions, 20261223182 if shift == 7 else 20261223183)
    return [Cell(len(group), shift+a, w*BIN) for (a, w), group in groups.items()]


def run():
    four.certificate(FIXTURES, range(7, 20))
    four.covariance(max_shift=19)
    positions, upper = budget.harmonic_positions(20261223181, 786432)
    floor = (-D(".521")*39*upper-D(1)/(2*65535)).exp()
    risk = budget.units.RISK/2+140*D(-31).exp()
    print("Harmonic hits, survival lower and combined risk", len(positions), floor, risk)
    assert ALPHA <= floor <= SUPPLY_CEILING and risk < budget.units.RISK
    panels = {}
    for shift in (7, 4):
        start = monotonic()
        panels[shift] = panel(shift, positions)
        print("Panel wall seconds", shift, round(monotonic()-start, 3))
    return panels


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all panel checks")
    with localcontext() as context:
        context.prec = 60
        run()
