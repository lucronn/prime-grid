"""Verify the short T4 receipt and reprice the prior 50% discovery model offline."""

from argparse import ArgumentParser
from decimal import Decimal as D
from math import isfinite

import gfn_bases as bases
import gfn_depth_mix as portfolio
from gfn_checks import BLOCK, lengths, span_cost
from gfn_prepare import schedule
from gfn_t4 import SCHEDULE, inspect_run, supervisor
from mersenne_guarded_replay import RACE


def measurements(log):
    lines = iter(log.splitlines())
    assert next(lines) == "DEVICE Tesla T4 7.5 D 90999989"
    assert next(lines) == "PASS parity malformed zero"
    assert next(lines) == "PASS wide 28 44 60 76 92 108"
    assert next(lines) == "PASS reverse alias square"

    def numbers(label, count):
        line = next(lines)
        assert line.startswith(label+" ")
        values = tuple(map(D, line[len(label):].split()))
        assert len(values) == count and all(isfinite(x) and x > 0 for x in values)
        return values

    elapsed, checking = numbers("CLEAN", 2)
    assert next(lines) == "FAULT mask 6 ratios 1 3 27"
    recovery, = numbers("RECOVERY", 1)
    blocks = {"MIXED": [], "PLAIN": []}
    auxiliary = []
    for i in range(4):
        order = ("MIXED", "PLAIN") if i % 2 == 0 else ("PLAIN", "MIXED")
        for label in order:
            blocks[label].append(numbers(f"{label} {i}", 2))
        auxiliary.append(numbers(f"AUX {i}", 3))
    gmp, = numbers("GMP", 1)
    assert next(lines) == "PASS GFN" and next(lines, None) is None
    print("Span, checking, recovery ms", elapsed, checking, recovery, "GMP seconds", gmp)
    mixed, plain = (max(lazy for lazy, wide in series) for series in blocks.values())
    square = max(wide for series in blocks.values() for lazy, wide in series)
    product, widen, compare = map(max, zip(*auxiliary))
    print("Maxima in ms, mixed plain wide product widen compare",
          mixed, plain, square, product, widen, compare)
    print("Clean arithmetic at maxima, ms", 131*square+45*product)
    return mixed, plain, square, product, widen, compare


def cost(mixed, plain, square, product, widen, compare):
    height = portfolio.HEIGHT
    nplain = bases.SHIFT*bases.L-1
    nmixed = height-2-nplain
    squares = products = conversions = checks = spans = cursor = 0
    for size in lengths(nmixed+nplain):
        s, p, _ = span_cost(size, cursor < nmixed)
        squares += s
        products += p
        conversions += (size-1)//BLOCK+2
        checks += 4
        spans += 1
        cursor += size
    assert (squares, products, conversions, checks, spans) == (3784224, 511904, 163010, 1272, 318)
    verification = (squares*square+products*product+conversions*widen+checks*compare)/1000+10*spans
    old_m, old_p = bases.archived_rates()["paired"]
    old_seconds = nmixed*old_m+nplain*old_p
    primary = nmixed*max(old_m, mixed/1000)+nplain*max(old_p, plain/1000)
    print("Seconds per GFN, primary, checking, spare at 10%", primary, verification, primary/10-verification)
    print("Projected checking %", 100*verification/primary)
    print("If using one-bit runs %", 100*((3743583*square+1789650*product
          + conversions*widen+checks*compare)/1000+10*spans)/primary)
    print("Wide independent power, max days", square*cursor/86400000)
    # Charge slower rates on either phase and any excess over the 32-day wide reserve.
    excess = max(D(0), cursor*square/1000-32*86400)
    archive = portfolio.Archive()
    assert abs(archive.work-float(old_seconds)) < 1e-6
    archive.slot = float(primary+max(verification, primary/10))+4624
    archive.fixed += float(41*D("1.10")*excess)
    revised = (archive.price[-1]+archive.fixed+bases.QUOTA*archive.slot+bases.RAW*60)/bases.YEAR
    probability = bases.score(height, bases.QUOTA)[0]
    benchmark = float(bases.BASELINES[0])
    print("61-bit original quota, net probability, years, saved %, speedup", probability, revised,
          100*(1-revised/benchmark), benchmark/revised)
    print("Fits checking reserve", verification <= primary/10,
          "beats comparison", revised < benchmark)

    # Reuse the partial-supply model, with the registered fourfold screen bill above 64 bits.
    for law in (portfolio.Law(), portfolio.Law(.80, 200, .99)):
        offers = [portfolio.optimize(archive, b, law) for b in portfolio.DEPTHS]
        best = min(offers, key=lambda offer: offer.bill())
        portfolio.audit(archive, best, law)
        years = best.bill()
        print(law, "depth, GFN, 9M, net probability, years, saved %, speedup",
              best.bits, best.gfn, best.mersenne, best.score, years,
              100*(1-years/benchmark), benchmark/years)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("attempt", nargs="?", default="")
    driver = supervisor()
    folder = driver.latest(RACE/"cuda-gfn-product", parser.parse_args().attempt)
    result = inspect_run(folder, driver)
    assert (folder/"source"/SCHEDULE).read_text() == schedule()
    cost(*measurements(result["trial"]))
