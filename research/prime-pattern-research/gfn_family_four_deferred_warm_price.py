"""Price the four final paired sweeps at the original modeled delivery threshold."""

from argparse import ArgumentParser
from bisect import bisect_right
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from pathlib import Path

from flint import ctx

from gfn_family_four_deferred_price import price, sensitivity
from gfn_family_four_deferred_warm_score import assess

trio = price.trio
joint = trio.joint
pilot = price.pilot
RECEIPTS = (
    ("gfn_family_four_deferred_warm.txt", D("180.08303324200003"),
     "96daece62ae5c951c4505fe9fc0e3f5de252c41dc90f344fd7348c88f168beea"),
    ("gfn_family_four_deferred_warm_repeat.txt", D("170.25228439299997"),
     "195743e9dbb438b30e274312a7e94c52434e62ecff6b4e026784992f94b2f666"),
)


def pooled(panels, totals):
    """Compute each rate from sums, retaining the maximum single observed peak."""
    bands = [[0]*3 for _ in range(14)]
    widths = [[0]*3 for _ in range(13)]
    peaks = [0]*3
    setup = trio.nanoseconds(panels[0].splitlines()[6].split()[1])
    assert len(panels) == 4
    for panel in panels:
        for line in panel.splitlines():
            if not line.startswith("TRIAL "):
                continue
            cells = line.split()
            bits, start, width, arm = map(int, cells[1:5])
            if width != trio.wave.WIDTH or start == trio.wave.WARM:
                continue
            position, remainder = divmod(start, width)
            band = bisect_right(joint.EDGES, position)-1
            physical = bits-2*int(arm != 0)
            assert not remainder and physical == position.bit_length()+44 and 0 <= band < 14
            ns = trio.nanoseconds(cells[-1])
            bands[band][arm] += ns
            widths[physical-71][arm] += ns
            peaks[arm] = max(peaks[arm], ns)
    assert tuple(map(sum, zip(*bands, strict=True))) == totals
    assert tuple(map(sum, zip(*widths, strict=True))) == totals
    stratified, uniform = [], []
    for arm in (1, 2):
        rates = tuple(joint.BASE_MS*F(b[arm], b[0]) for b in bands)
        stratified.append(trio.Screen(rates, max(F(setup, 10**6), joint.BASE_SETUP)))
        stress = max(F(totals[arm], totals[0]), max(F(w[arm], w[0]) for w in widths),
                     F(peaks[arm], 10**6)/joint.BASE_MS, F(setup, 10**6)/joint.BASE_SETUP)
        uniform.append(trio.Screen(tuple(stress*x for x in joint.UNIFORM), stress*joint.BASE_SETUP))
        print("Arm, peak ns, setup ns, uniform ratio", arm, peaks[arm], setup, float(stress))
    return {"stratified": stratified, "uniform": uniform}


def replay(index):
    name, outer, digest = RECEIPTS[index]
    raw = Path(__file__).with_name(name).read_bytes()
    assert sha256(raw).hexdigest() == digest
    panels, scored, passed = assess(dict(trial=raw.decode("ascii"), trial_seconds=outer), index)
    assert passed
    print("Panel, scored at or above 74 C", 8+index, scored["min_c"] >= 74)
    price.paired_windows("\n".join(panels))
    # Replaying four identical sweeps must give the old one-sweep tariff.
    with redirect_stdout(None):
        for text in panels:
            stats = trio.scorer.verify(dict(trial=text, trial_seconds=outer), index)
            totals = tuple(int(t*10**9) for t in stats["totals"])
            single = trio.screens(text, index, totals)
            assert pooled([text]*4, tuple(4*t for t in totals)) == single
    return pooled(panels, scored["totals_ns"])


def run(paths):
    panels = [replay(index) for index in range(len(RECEIPTS))]
    with redirect_stdout(None):
        factors, setup, interval = price.warm.clocks(price.warm.TRIAL.read_text())
    assert max(factors.values()) <= price.STATIC
    fees = setup, interval
    costs = pilot.inventory(paths)
    limits = [cache(pilot.largest(costs, i)) for i in range(1, 4)]
    print("Delivery target", pilot.height.TARGET)
    for density, plans, scores, funded in pilot.roots.plans_for(paths):
        assert [p.tick for p in plans] == list(range(82*16, 85*16+1))
        rows = []
        for plan in plans:
            before, score = scores[plan.tick]
            assert before < pilot.height.TARGET <= score
            assert plan.grants == pilot.height.check.retry_count(plan.jobs)
            rows.append(pilot.reserve(plan, plan.bill(price.STATIC, 0), limits, *fees))
        for number, policies in enumerate(panels, 8):
            for policy, pair in policies.items():
                print("Panel, relative yield, policy", number, density, policy)
                price.compare(rows, pair, fees, funded, scores)
                if policy == "stratified" and density == 1:
                    sensitivity(rows, pair)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all receipt and cost checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("paths", type=Path, nargs=3, help="40-bit inventory and both rank streams")
    with ctx.workprec(224), localcontext(prec=70):
        run(cli.parse_args().paths)
