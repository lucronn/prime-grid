"""Reprice the original GFN portfolio with wider screening immediately above 61 bits."""

from decimal import localcontext
import json

from gfn_bases import ARCHIVE, RAW, YEAR
from gfn_depth_mix import Archive, DEPTHS, FLOOR, Law, audit, optimize
from mersenne_guarded_replay import digest


def seconds(bits, factor, start):
    # The narrow interval is paid once. Each additional band doubles in width.
    return start*(1+factor*((1 << (bits-61))-1))


def narrow_control():
    """Read both no-character-filter timings. They do not measure wide arithmetic."""
    folder = ARCHIVE/"tf/cuda"
    report = json.loads((folder/"report.json").read_bytes())
    for name, expected in report["source"].items():
        assert digest(folder/"source"/name) == expected
    source = (folder/"source/quartet_tf.cu").read_text()
    power = (folder/"source/quartet_tf_power.cuh").read_text()
    assert "width = 8192;" in source and "blocks = 8192;" in source
    assert "if (Mode == 0) return 0;" in source and "q < 2^61" in power
    rows = [line.split() for line in report["log"].splitlines() if line.startswith("COMPARE ")]
    assert len(rows) == 2 and rows[0][1:3] == rows[1][1:3]
    positions = 8192**2
    elapsed = [float(row[3]) for row in rows]
    assert all(0 < t < 1 for t in elapsed)
    scan = (1 << (67-23))-1
    budget = seconds(67, 4, 60)
    required = scan/budget
    print("Narrow T4, k positions, unmasked powers, seconds", positions, rows[0][1], elapsed)
    print("67-bit whole-scan budget, seconds, k/s, slowdown vs slower narrow sample",
          budget, round(required), round(positions/max(elapsed)/required, 3))


def study(archive, name, law):
    # Screening all raw inputs makes price independent of the quota at fixed depth.
    offers = [optimize(archive, bits, law) for bits in DEPTHS]
    assert all(offers) and RAW == 4_620_694
    for factor, start in ((1, 60), (4, 60), (16, 60), (4, 600)):
        for model in ("original", "incremental"):
            def bill(offer):
                if model == "original":
                    return offer.bill(factor, start)
                return offer.years+RAW*seconds(offer.bits, factor, start)/YEAR

            assert bill(offers[0]) == offers[0].bill(factor, start)
            best = min(offers, key=bill)
            years = bill(best)
            # Even fractional Mersenne jobs at any other depth cannot beat this depth.
            assert years < min(bill(o)-o.years+o.lower for o in offers if o != best)
            score = float(audit(archive, best, law, selected=False))
            assert score >= FLOOR and abs(score-best.score) < 1e-12
            per_base = round((years-best.years)*YEAR/RAW)
            print(name, factor, start, model, best.bits, per_base, best.gfn, best.mersenne,
                  f"{score:.12f}", f"{years:.5f}")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 55
        narrow_control()
        stock = Archive()
        print("Law factor start_s model bits screen_s/raw GFN Mersenne score T4_years")
        study(stock, "nominal", Law())
        study(stock, "combined", Law(supply=.80, dispersion=200, rates=.99))
