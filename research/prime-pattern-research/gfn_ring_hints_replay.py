"""Verify the three-slot streaming trial and score the final four balanced rounds."""

from argparse import ArgumentParser
from dataclasses import replace

import gfn_ring_chain_replay as chain
import gfn_ring_rows_replay as rows
from gfn_ring_hints_t4 import Trial
from gfn_ring_order_bounds import summarize
from gfn_ring_stream_replay import PHASE_TARGET, position_check


WARMUP = 12


def order_diagnostics(scored, bracket):
    """Describe launch order sensitivity without changing the decision."""
    position_check(scored)
    gains = []
    for position in range(3):
        group = [row for row in scored if row.order[position] == "R"]
        assert len(group) == 16
        gains.append(chain.saving(group, "R", "F"))
    chain.show("R vs F saved % when R runs first, second, last", gains)
    for label, group in [("All", scored), *chain.by_phase(scored), ("Between controls", bracket)]:
        bound = summarize(group)
        saving = 100*(1-bound.revised/bound.trend)
        print(label, "retrospective linear order adjustment saved %", round(float(saving), 6))


def score(records):
    # The row harness returns rounds 10–15. Keep the final four and map their
    # labels to rounds 2–5 for the original chain's two-half comparison.
    assert len(records) == 72 and {r.cycle for r in records} == set(range(10, 16))
    scored = [replace(r, cycle=r.cycle-WARMUP+2) for r in records if r.cycle >= WARMUP]
    passed = chain.evaluate(scored)
    gains = [chain.saving(group, "R", "F") for _, group in chain.by_phase(scored)]
    chain.show("Hints vs faster control, mixed and plain saved %", gains)
    bracket = [row for row in scored if row.order[1] == "R"]
    assert len(bracket) == 16
    for label, group in (("All", scored), ("Between controls", bracket)):
        boundaries = sum(row.steps-1 for row in group)
        saved = chain.total(group, "F")-chain.total(group, "R")
        slower = sum(max(r.times["C"], r.times["D"]) for r in group)
        gains_by_control = [chain.saving(group, "R", ref) for ref in ("F", "A")]
        gains_by_control.append(100*(1-chain.total(group, "R")/slower))
        chain.show(label+" saved % vs faster, mean, slower control", gains_by_control)
        print(label, "µs saved per internal call vs faster control", round(1000*saved/boundaries, 6))
    passed &= min(gains) > PHASE_TARGET
    print("Advance hints", passed)
    order_diagnostics(scored, bracket)
    return passed


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt")
    parser.add_argument("manifest", help="expected SHA256 of the sorted JSON source hash map")
    args = parser.parse_args()
    score(rows.verified_rows(args.attempt, Trial, args.manifest))
