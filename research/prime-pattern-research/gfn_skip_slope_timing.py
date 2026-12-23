"""Independent exact timing and 32-way price audit of a raw compact-row transcript.

Use audit(report["trial"], trial_seconds=report["trial_seconds"]) then transfer(*runs).
All elapsed values are milliseconds. The source, compiler, allocation, release and
meter checks in gfn_skip_slope_replay.py are still required for hardware credit.
"""

from dataclasses import dataclass
from fractions import Fraction as F
import re


# Device, shift, first phase, high 29 bits and mixed block populations.
SCHEDULES = {
    "DEVICE Tesla T4 7.5 D 425666959249 W 3": ("one", 1, "1113F088", (183, 208, 196, 197)),
    "DEVICE Tesla T4 7.5 D 55826137939 W 3": ("four", 0, "1384FA3E", (197, 202, 196, 201)),
}
LENGTHS = ((396, 396, 396, 396), (384, 384, 384, 385))
SHARED_KIB = (32, 32, 16, 15, 15, 32, 32, 16, 15, 15, 32, 32, 32, 32, 17, 13, 13, 32, 32)
HELD_KIB = SHARED_KIB[:15]+(7, 7)+SHARED_KIB[17:]
FLOORS = tuple(map(F, ("6.48008869930816857", "6.51993273160819188", "23.203218", "7.853344")))
Pair = tuple[F, F]


def gain(original, revised):
    return 100*(original-revised)/original


@dataclass(frozen=True)
class Phase:
    rows: tuple[Pair, ...]
    means: Pair
    saved_pct: F
    halves_pct: Pair
    order_pct: Pair
    slots_pct: Pair
    drift_pct: Pair
    adjacent_pct: tuple[F, ...]

    @property
    def passed(self):
        return (min(*self.halves_pct, *self.order_pct, *self.slots_pct) > 0
                and max(map(abs, self.drift_pct)) <= 2)


def phase_stats(rows, first):
    """Rows contain ordered (original, revised) ms/step, even for revised-first runs."""
    original, revised = zip(*rows, strict=True)
    halves = [(sum(arm[:4]), sum(arm[4:])) for arm in (original, revised)]
    slots = [[sum(t for t, lead in zip(arm, first, strict=True) if lead == order)
              for order in (0, 1)] for arm in (original, revised)]
    means = (sum(original)/8, sum(revised)/8)
    return Phase(
        rows, means, gain(*means),
        tuple(gain(a, b) for a, b in zip(*halves, strict=True)),
        tuple(gain(a, b) for a, b in zip(*slots, strict=True)),
        (gain(slots[0][0], slots[1][1]), gain(slots[0][1], slots[1][0])),
        tuple(-gain(a, b) for a, b in halves),
        tuple(gain(sum(original[i:i+2]), sum(revised[i:i+2])) for i in range(0, 8, 2)),
    )


@dataclass(frozen=True)
class Audit:
    point: str
    phases: tuple[Phase, Phase]
    steps: int
    totals: Pair
    saved_pct: F
    wins: int
    draw: F
    export: F
    bridges: tuple[F, ...]
    spent: F
    residency_ok: bool

    @property
    def passed(self):
        return self.residency_ok and self.saved_pct >= 1 and all(p.passed for p in self.phases)


def audit(lines, *, legacy=False, root=False, wings=False, held=False, trial_seconds=None):
    """Check the raw schedule. Set legacy only for the earlier, bridge-free split worker."""
    if sum((legacy, root, wings, held)) > 1:
        raise ValueError("conflicting worker types")
    rows = lines.splitlines() if isinstance(lines, str) else list(lines)
    expected = 187 if legacy else 194
    if len(rows) != (192 if held else expected) or rows[0] not in SCHEDULES:
        raise ValueError("unrecognized interval length or device")
    point, reverse, prefix, counts = SCHEDULES[rows[0]]
    cursor = iter(rows[1:])
    spent = F(0)
    draws, exports = [], []

    def expect(label):
        if next(cursor) != label:
            raise ValueError("expected "+label)

    def fields(label, size, pattern):
        parts = next(cursor).split(" ")
        if (" ".join(parts[:-size]) != label or len(parts[-size:]) != size or
                any(not re.fullmatch(pattern, part) for part in parts[-size:])):
            raise ValueError("invalid fields for "+label)
        return parts[-size:]

    def timed(label, size, repeat=1):
        nonlocal spent
        values = tuple(map(F, fields(label, size, r"[0-9]+\.[0-9]{7}")))
        if min(values) <= 0:
            raise ValueError("nonpositive time in "+label)
        spent += repeat*sum(values)
        return values

    def export(phase, index):
        exports.extend(timed(f"EXPORT {phase} {index}", 3))

    clean = True
    resources = SHARED_KIB[:12] if legacy else SHARED_KIB
    if held:
        resources = HELD_KIB
    for k, kib in enumerate(resources):
        registers, local, shared, blocks = map(int, fields(f"KERNEL {k}", 4, "[0-9]+"))
        threads = 512 if kib == 32 else 256
        if not 1 <= registers <= 255 or shared != 1024*kib:
            raise ValueError("unexpected register count or shared bytes")
        register_bytes = 4*threads*((registers+7)//8)*8
        if not 1 <= blocks <= min(1024//threads, 64//kib, 262144//register_bytes):
            raise ValueError("impossible occupancy")
        clean &= local == 0
        if k in (5, 6, 10, 11, 12, 13, 17, 18):
            clean &= blocks == 2
        if k in (7, 14):
            clean &= blocks >= 3
    if legacy:
        for multiplier in (1, 3):
            split = list(map(int, fields(f"SPLIT {multiplier} 75", 6, "[0-9]+")))
            if not 1 <= split[0] <= 64 or split[1:] != [0, 0, 1024, 1, 65536]:
                raise ValueError("invalid split kernel")

    export(-1, 0)
    for phase in (-1, 0, 1):
        draw, *refresh = timed(f"DRAW {phase}", 4)
        draws.append(draw+max(refresh))
        export(phase, -1)
        if phase == -1:
            for index in (27, 28, 29):
                export(-1, index)
            expect(f"START {prefix} GMP 0 27 28 DAMAGE {18 if legacy else 20} 4194304")
    bridges = () if legacy or held else (timed("BRIDGE 0", 1)[0], timed("BRIDGE 1", 1)[0])

    for block in range(4):
        for visit in (0, 1):
            phase = (reverse+block+visit) % 2
            count = LENGTHS[phase][block]
            triples = 0 if phase else counts[block]
            timed(f"BLOCK {phase} {block} {count} {triples}", 1, count)
            for part in range(6):
                order = 5-part if visit else part
                length = count//6 + (count%6 if part == 5 else 0)
                timed(f"SLICE {part} {order} {length}", 3, length)
            export(phase, block)

    samples = [[], []]
    orders = [[], []]
    for index, lead in enumerate("011001101001"):
        for visit in (0, 1):
            phase = (reverse+index+visit) % 2
            clock, temp = map(int, fields(f"SENSOR {index} {phase}", 2, "[0-9]+"))
            if not (1 <= clock <= 3000 and 0 <= temp <= 120):
                raise ValueError("invalid telemetry")
            count = sum(LENGTHS[phase])
            expect(f"REPLAY {index} {phase} {count} {0 if phase else sum(counts)}")
            first = (int(lead)+phase+1-reverse) % 2
            pair = timed(f"INTERVAL {first} {count}", 2, count)
            expect(f"MATCH {index} {phase}")
            if index >= 4:
                samples[phase].append(pair)
                orders[phase].append(first)
    success = "PASS SKIP ROOT" if root else "PASS SKIP SLOPE"
    if wings:
        success = "PASS SKIP WINGS"
    if held:
        success = "PASS SKIP HELD"
    expect("PASS RING INTERVAL" if legacy else success)
    if trial_seconds is not None and spent > 1000*F(str(trial_seconds)):
        raise ValueError("timed work exceeds trial duration")

    phases = tuple(phase_stats(tuple(samples[p]), orders[p]) for p in (0, 1))
    steps = tuple(8*sum(lengths) for lengths in LENGTHS)
    totals = tuple(sum(steps[p]*phases[p].means[arm] for p in (0, 1)) for arm in (0, 1))
    wins = sum(o > v for phase in phases for o, v in phase.rows)
    return Audit(point, phases, sum(steps), totals, gain(*totals), wins, max(draws),
                 max(exports), bridges, spent, clean)



# Certified 32-way endpoints from gfn_ring_interval_cost, nominal and .99 density.
# Keep the inputs pinned here so this calculation never calls the Decimal pricer.
PLANS = ((1569772, 3127114, 825148097280, 8196297),
         (1585636, 3158640, 828444956368, 8245653))


def prices(mixed, plain, draw, export):
    """Exact T4-years including the width kink, retries, screens and four extra days."""
    boundary = (683*draw+684*export)/1000-F("21.21948519")
    per_job = F("51851.49242171159813891905010697662191054666591866804513443")+318*boundary
    retry = F("4708.23922899950")+F("1.05")*(boundary+1048576*max(mixed, plain)/1000)
    fixed = F("3759318812.39411766600")+4*86400
    costs = []
    for cap, retries, credit, high in PLANS:
        def primary(jobs):
            width = max(0, credit-320000000*(cap-jobs))
            moved = 8388608*(high if plain > mixed else 3*jobs)
            steps = (324804230*jobs-width)*mixed+8388607*jobs*plain+moved*(plain-mixed)
            return jobs*per_job+steps/1000

        # When mixed costs more, consider either side of the width-credit kink.
        kink = cap-credit//320000000
        lengths = (cap, kink, kink-1) if mixed > plain else (cap,)
        seconds = max(map(primary, lengths))+retries*retry+fixed
        costs.append(F("1517.5431112106")+seconds/31557600)
    return tuple(costs)


@dataclass(frozen=True)
class Transfer:
    original: Pair
    revised: Pair
    adverse: Pair
    draw: F
    bridge: F
    export: F
    frozen_years: Pair
    original_years: Pair
    revised_years: Pair
    adverse_years: Pair

    @property
    def price_passed(self):
        return all(v < min(o, f) for v, o, f in zip(
            self.revised_years, self.original_years, self.frozen_years, strict=True))


def transfer(*runs):
    """Pool raw halves and adjacent pairs before maximizing over runs or applying floors."""
    if not runs or len({bool(r.bridges) for r in runs}) != 1:
        raise ValueError("supply runs for one worker type")
    rates = []
    for phase in (0, 1):
        anchors = [FLOORS[phase]]
        revised_ratios, adverse_ratios = [], []
        for run in runs:
            rows = run.phases[phase].rows
            for i in (0, 4):
                original, revised = zip(*rows[i:i+4], strict=True)
                anchors.append(max(original))
                revised_ratios.extend((sum(revised)/sum(original), max(revised)/max(original)))
            for i in range(0, 8, 2):
                o, v = zip(*rows[i:i+2], strict=True)
                adverse_ratios.append(max(v)/min(o))
        # The anchor dominates every original observation, so max(v/o)*anchor
        # already covers every observed revised maximum as well as both means.
        anchor = max(anchors)
        revised = anchor*max(revised_ratios)
        rates.append((anchor, revised, max(revised, anchor*max(adverse_ratios))))
    original, revised, adverse = zip(*rates, strict=True)
    draw = max(FLOORS[2], *(run.draw for run in runs))
    bridge = max((b for run in runs for b in run.bridges), default=F(0))
    export = max(FLOORS[3], *(run.export for run in runs))
    return Transfer(original, revised, adverse, draw, bridge, export,
                    prices(*FLOORS), prices(*original, draw, export),
                    prices(*revised, draw+bridge, export), prices(*adverse, draw+bridge, export))



def self_check():
    """Use the earlier real receipt and fresh synthetic compact schedules as controls."""
    from hashlib import sha256
    import json

    from gfn_grid_timing import exponent_head
    from gfn_skip_interval_fixtures import fixture, kernels
    from gfn_skip_slope_replay import parser
    from mersenne_guarded_replay import RACE

    path = RACE/"cuda-gfn-ring-interval-one"/"72c9648fce724d76b2dc8927c99dda8e"/"report.json"
    data = path.read_bytes()
    assert sha256(data).hexdigest() == "eb869bbaa7d6d04967015afd721c535b3c3ed07cc33eadad542a70fbd46faec6"
    receipt = json.loads(data)
    old = audit(receipt["trial"], legacy=True, trial_seconds=receipt["trial_seconds"])
    fees = transfer(old)
    assert old.passed and fees.price_passed and fees.bridge == 0
    assert (old.wins, old.steps, old.totals) == (16, 24968, (F("115751.8629402"), F("113760.0233220")))
    assert round(old.saved_pct, 6) == F("1.720784")
    assert tuple(round(x, 9) for x in fees.revised) == (F("6.357402635"), F("6.459828552"))
    expected = ("112729.032848", "113852.375993", "110854.743089", "111958.568484",
                "111187.718984", "112294.615221")
    years = fees.frozen_years+fees.revised_years+fees.adverse_years
    assert tuple(round(x, 6) for x in years) == tuple(map(F, expected))
    print(f"Archived split: {old.wins}/16 wins, {old.steps} steps, {old.saved_pct:.6f}% saved.")
    print("Frozen, revised, adverse T4-years:", *(f"{x:.6f}" for x in years))

    kernel_lines, entries = kernels(None, parser)
    pooled = []
    for point in ("one", "four"):
        report = fixture(point, f"{exponent_head(point):b}", kernel_lines, "".join(entries), parser)
        lines = report["trial"].splitlines()
        run = audit(lines, trial_seconds=report["trial_seconds"])
        assert run.passed and run.point == point and run.saved_pct == F(50, 3)
        assert run.spent == 1000*report["trial_seconds"]
        assert transfer(run).price_passed

        def reject(trial, seconds=None):
            try:
                audit(trial, trial_seconds=seconds)
            except ValueError:
                return
            raise AssertionError("damaged schedule passed")

        for i in range(len(lines)):
            reject(lines[:i]+["MALFORMED"]+lines[i+1:])
        reject(lines, report["trial_seconds"]-1)
        reject(report["trial"].replace("BRIDGE 0 2.0000000", "BRIDGE 0 0.0000000"))
        reject(report["trial"].replace("INTERVAL 1 1584", "INTERVAL 0 1584"))
        reject(report["trial"].replace("720 76", "720 121"))
        reject(report["trial"].replace("DAMAGE 20", "DAMAGE 18"))
        assert not audit(report["trial"].replace("KERNEL 14 72 0 17408 3", "KERNEL 14 72 0 17408 2")).passed

        def retime(rates):
            changed = lines.copy()
            for i, row in enumerate(lines):
                if row.startswith("INTERVAL "):
                    index = int(lines[i-1].split()[1])
                    if index >= 4:
                        o, v = rates(index, int(row.split()[1]))
                        changed[i] = f"{row.rsplit(' ', 2)[0]} {F(o):.7f} {F(v):.7f}"
            return audit(changed)

        assert retime(lambda i, a: (6, "5.94")).passed
        assert not retime(lambda i, a: (6, "5.9400001")).passed
        assert retime(lambda i, a: (6 if i < 8 else "6.12", 5)).passed
        assert not retime(lambda i, a: (6 if i < 8 else "6.1200001", 5)).passed
        halves = retime(lambda i, a: (6, "6.001") if i < 8 else ("6.12", "5.9"))
        direct = retime(lambda i, a: (7, 5) if a else (6, "6.1"))
        slots = retime(lambda i, a: (7, "6.1") if a else (6, 5))
        assert all(r.saved_pct > 1 and not r.passed for r in (halves, direct, slots))
        assert min(halves.phases[0].halves_pct) < 0
        assert min(direct.phases[0].order_pct) < 0 < min(direct.phases[0].slots_pct)
        assert min(slots.phases[0].slots_pct) < 0 < min(slots.phases[0].order_pct)
        expensive = audit(report["trial"].replace("BRIDGE 0 2.", "BRIDGE 0 5000."))
        assert expensive.passed and not transfer(expensive).price_passed
        pooled.append(run if point == "one" else retime(lambda i, a: (8, 4)))
        print(point, "synthetic: 194 malformed rows, 5 field or wall errors and timing controls rejected.")

    both = transfer(*pooled)
    assert both.original == (8, 8) and both.revised == (F(20, 3), F(20, 3))
    assert (both.draw, both.bridge, both.export) == (FLOORS[2], 4, FLOORS[3])
    assert not both.price_passed
    print("Pooled cross-run rate, bridge and price checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable self-check assertions")
    self_check()
