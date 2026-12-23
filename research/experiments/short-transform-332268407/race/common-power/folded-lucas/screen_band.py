"""Reprice the earlier conditional screens after the complete 30-bit sieve."""

from decimal import Decimal, localcontext
from fractions import Fraction
import json
from math import ceil, comb
import sys

from flint import ctx

from paired_band import REPORT
from phase_screen import campaign
from shift_budget import HERE, PPB, SCALE, Rule, budget, walk


def check_retention(count, keep_ppb, base, success, overrun):
    """Independently sum the cases 0, 1, 2, 3 and >=4 using decimal arithmetic."""
    with localcontext() as context:
        context.prec = 65
        d = Decimal(base["density_per_quadrillion_floor"])/10**15
        keep = Decimal(keep_ppb)/PPB
        remaining = Decimal(1)
        hit = Decimal(0)
        for h in range(4):
            mass = comb(count, h)*d**h*(1-d)**(count-h)
            remaining -= mass
            hit += mass*(1-(1-keep)**h)
        hit += remaining*(1-(1-keep)**4)
        # Each overrun rounded upwards by less than one ppb. False passes
        # contribute under 2^-105 in all four calculations.
        assert abs(PPB*hit-overrun-success) < 1
        assert success > PPB//2


def evaluate():
    sieve = json.loads(REPORT.read_bytes())
    earlier = json.loads((HERE/"shift_budget.json").read_bytes())["result"]
    phases = json.loads((HERE/"phase_screen.json").read_bytes())["result"]["budgets"]
    slots = sieve["result"]["families"]["riesel"]["after"]
    density = sieve["result"]["model"]["riesel_density_per_quadrillion_floor"]
    seconds = earlier["screening_seconds"]-ceil(sieve["seconds"]["total"])
    base = dict(density_per_quadrillion_floor=density, screening_seconds=seconds)
    pairs = {}
    for name, n, cap in (("strong", 6_210_000, 21_900_000), ("weak", 10_800_000, 143_100_000)):
        saved = earlier[name]
        assert n <= slots
        trial = budget(Rule(**saved["rule"]), saved["prime_min_ppb"], n, cap, density, seconds)
        check_retention(n, trial["prime_keep_ppb_floor"], base,
                        trial["modeled_success_ppb_floor"], trial["overrun_ppb_ceiling"])
        pairs[name] = trial

    rule = Rule(**phases["cube_rule"])
    false, *raw = walk(rule, 346_000_000, True)
    moments = [Fraction(value, SCALE) for value in raw]
    keep = walk(rule, 865_999_999, False)[0]*PPB//SCALE
    assert keep == phases["cube"]["keep_ppb"]
    cube = campaign(6_300_000, 11_550_000, rule.rounds, keep, moments,
                    Fraction(6_300_000*false, SCALE), base)
    full = campaign(4_860_000, 10_050_000, 256, phases["full"]["keep_ppb"],
                    (2, 512, 2*256**3), Fraction(4_860_000, 2**128), base)
    for row in (cube, full):
        assert row["count"] <= slots
        check_retention(row["count"], row["keep_ppb"], base, row["success_ppb_floor"],
                        row["overrun_ppb_ceiling"])
    return dict(**base, available_positions=slots, pairs=pairs, cube=cube, full=full)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record only on first run")
    ctx.prec = 192
    result = evaluate()
    path = HERE/"screen_band.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert result == json.loads(path.read_bytes())
    print(json.dumps(result, indent=2))
