"""Offline row-balance model using published sm_75 paths for both multipliers.

Each triple counts warp instruction visits, encoded issue spacing and wait
sites. The scheduler model assigns warp w to w % 4. It prices the common
overhead once, outside the maxima. None of these counters measure time.
"""

from collections import Counter
from functools import cache
from pathlib import Path


WEIGHTS = {
    "F": (603, 1162, 44),
    "I": (643, 1214, 45),
    "idleI": (18, 62, 1),
    "C": (337, 807, 20),
    "idleC": (10, 41, 1),
    "skip": (348, 857, 21),
    "seed": (515, 1338, 33),
}
# On tile zero even the surplus warps participate in the 512-thread
# initialization barrier. Approximate this increment by skip minus C.
WEIGHTS["idleInit"] = tuple(a+b-c for a, b, c in
                            zip(WEIGHTS["idleC"], WEIGHTS["skip"], WEIGHTS["C"], strict=True))
FIXED = (4_935_208, 23_276_562, 581_656)
SHARE = .653773
BEFORE = (0,)*8 + (16,)*32
AFTER = (16,)*8 + (12,)*32
METRICS = ("visits", "spacing", "waits")


def _sum(vectors):
    return tuple(map(sum, zip(*vectors, strict=True)))


def _max(vectors):
    return tuple(map(max, zip(*vectors, strict=True)))


@cache
def _block(column, phase, width):
    """Active rows occupy a prefix of the upper half, with warp 16 seeding."""
    if not width or phase == "idle":
        upper = ("idleC",)*16
    elif phase == "initial":
        upper = ("seed",) + ("skip",)*(width-1) + ("idleInit",)*(16-width)
    else:
        upper = ("C",)*width + ("idleC",)*(16-width)
    roles = (column,)*16 + upper
    schedulers = [_sum(WEIGHTS[key] for key in roles[i::4]) for i in range(4)]
    return roles, _sum(schedulers), _max(schedulers)


def _epochs(table, widths):
    """Group equal epochs only after checking the physical column bank and tile."""
    assert len(table) == 40 and all(len(row) == 143 for row in table)
    assert sum(widths) == 512
    tiles = [word >> 24 for word in table[8][:-1]]
    assert [t for t in tiles if t != 255] == list(range(128))
    epochs = Counter()
    for epoch, tile in enumerate(tiles):
        columns = []
        for row, width in zip(table, widths, strict=True):
            word = row[epoch]
            assert word >> 24 == (tile if width else 255)
            action = word & 3
            if action:
                field = ((word >> 13) & 2047) % 11
                assert (row[-1] >> (4*((word >> 2) & 1))) & 15 == field
            columns.append(("idleI", "F", "I")[action])
        phase = "idle" if tile == 255 else "initial" if tile == 0 else "regular"
        epochs[tuple(columns), phase] += 1
    return epochs


def _bodies(epochs, widths):
    """Scale each per-epoch maximum to the same units as the sum."""
    totals = {"sum": [], "CTA": [], "scheduler": []}
    counts = Counter()
    for (columns, phase), repeats in epochs.items():
        blocks = [_block(column, phase, n) for column, n in zip(columns, widths, strict=True)]
        roles, loads, peaks = zip(*blocks, strict=True)
        for row in roles:
            counts.update({k: repeats*v for k, v in Counter(row).items()})
        totals["sum"].append(tuple(repeats*x for x in _sum(loads)))
        totals["CTA"].append(tuple(40*repeats*x for x in _max(loads)))
        totals["scheduler"].append(tuple(160*repeats*x for x in _max(peaks)))
    assert counts.total() == 1280*142
    assert counts["I"] == counts["F"] == 45_056
    assert counts["C"] == 512*127 and counts["seed"]+counts["skip"] == 512
    assert counts["seed"] == sum(n > 0 for n in widths)
    assert counts["idleInit"] == 16*counts["seed"]-512
    bodies = {name: _sum(values) for name, values in totals.items()}
    assert bodies["sum"] == _sum(tuple(n*x for x in WEIGHTS[k]) for k, n in counts.items())
    return bodies


def _certificate(epochs):
    """Prove minimum summed scheduler peaks for a single static prefix split.

    With an integral peak strictly below the proposed one, each block can
    take at most its largest admissible prefix. A sum below 512 rules out
    improvement even with freely chosen row boundaries. For the exceptional
    epoch, restrict blocks 18..39 to 12 rows, then price breaking that cap
    across the repeated 18-forward, 22-inverse epochs.
    """
    common = (("F",)*18 + ("I",)*22, "regular")
    assert epochs[common] == 49
    for j, metric in enumerate(METRICS):
        tight = all_active = possible = 0
        for (columns, phase), repeats in epochs.items():
            if phase == "idle":
                tight += repeats
                continue
            loads = {key: [_block(key, phase, n)[2][j] for n in range(17)]
                     for key in set(columns)}
            peak = max(loads[k][n] for k, n in zip(columns, AFTER, strict=True))
            capacity = {k: max(n for n, x in enumerate(values) if x < peak)
                        for k, values in loads.items()}
            seats = sum(capacity[k] for k in columns)
            if phase == "regular" and "idleI" not in columns:
                assert seats < 512
                all_active += repeats
            if seats < 512:
                tight += repeats
                continue
            assert phase == "regular" and columns == ("F",)*18 + ("I",)*11 + ("idleI",)*11
            restricted = sum(min(capacity[k], 12 if i >= 18 else 16)
                             for i, k in enumerate(columns))
            assert restricted < 512
            # Even removing all useful carry work leaves four column warps.
            possible += repeats*(peak-max(values[0] for values in loads.values()))
        assert (all_active, tight) == (122, 141)
        old_peak = _block("F", "regular", 16)[2][j]
        penalty = min(_block("I", "regular", n)[2][j] for n in range(13, 17))-old_peak
        assert penalty*epochs[common] > possible
        print(metric, "scheduler optimum, tight epochs, full-column regular epochs,"
              " exceptional saving cap, forced penalty", tight, all_active, possible,
              penalty*epochs[common])


def compare(before, after):
    """Compare the two block-major mapped tables, including their bank tags."""
    if not __debug__:
        raise RuntimeError("Enable schedule and cost checks")
    epochs = _epochs(before, BEFORE)
    assert epochs == _epochs(after, AFTER)
    for old, new in zip(before, after, strict=True):
        assert old[-1] == new[-1]
        assert all((a ^ b) & 0xffffff == 0 for a, b in zip(old[:-1], new[:-1], strict=True))
    _certificate(epochs)
    original = _bodies(epochs, BEFORE)
    proposed = _bodies(epochs, AFTER)
    # Eight more copies of the seed warp, plus 128 surplus initializations.
    assert _sum((proposed["sum"], tuple(-x for x in original["sum"]))) == (2744, 10248, 224)
    print("Body units: visits, spacing, wait sites. Common overhead once per pipeline", FIXED)
    result = {}
    for name in original:
        print(name, "bodies before and after", original[name], proposed[name])
        old = _sum((original[name], FIXED))
        new = _sum((proposed[name], FIXED))
        result[name] = old, new
        print(name, "including overhead", old, new)
        for metric, x, y in zip(METRICS, old, new, strict=True):
            fraction = (x-y)/x
            step = SHARE*fraction
            print(metric, "pipeline saving %, proportional step saving %, step speedup",
                  round(100*fraction, 7), round(100*step, 7), round(1/(1-step), 8))
        # Uniform extra work on all 16 upper warps shifts every block and
        # every scheduler equally. Charge spacing separately from visits.
        for rounds in (128, 142):
            units = 40*16*rounds
            print("Extra instruction per upper warp for", rounds, "epochs, visits", units,
                  "step penalty pp per visit / spacing unit, break-even units",
                  *(round(100*SHARE*units/x, 7) for x in old[:2]),
                  *(round((x-y)/units, 6) for x, y in zip(old[:2], new[:2], strict=True)))
    return result


def verify_native(path):
    """Check both published kernel images and recover the original weights offline."""
    if not __debug__:
        raise RuntimeError("Enable native image checks")
    import gfn_family_four_rootshift_native as native
    import gfn_fourth_link_cost as cost

    folder = Path(path)
    code, times, digests, schedule = cost.native(folder)
    kernels, signature = native.modules(folder, digests)
    assert signature == native.SIGNATURE["published"]
    layout = native.blocks(folder)
    table = native.rows((folder/cost.MAPPED_TABLE).read_text())
    bodies = _bodies(_epochs(table, BEFORE), BEFORE)
    _, active = schedule
    assert active == 78
    for role in ("pipeline1", "pipeline3"):
        key, digest, _ = kernels[role]
        assert digest == native.KERNELS["B."+role]
        body, timing = code[key], times[key]
        paths, start, end = native.kernel_paths(body, "published")
        weights = {k: native.tally(p, timing) for k, p in paths.items()}
        expected = {k: WEIGHTS[k] for k in ("F", "I", "idleI", "idleC")}
        expected["T"] = WEIGHTS["I"]
        expected.update({k+half: WEIGHTS[k] for half in ("lo", "hi")
                         for k in ("C", "skip", "seed")})
        assert weights == expected
        assert native.prices(layout, weights) == (bodies["sum"], bodies["CTA"])
        for banks, delta in ((active, (0, 0, 0)), (80, (392, 1798, 24))):
            runs = native.overhead(body, start, end, banks)
            fixed = cost.total(*((n, native.tally(p, timing)) for n, p in runs))
            assert fixed == _sum((FIXED, delta))
        assert cost.fourth_resident(body, timing, *schedule) == _sum((FIXED, bodies["sum"]))
        print("Verified published weights and overhead", role, digest)
    return table
