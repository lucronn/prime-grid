"""Matched whole-window comparison of the fused square kernel on one host thread."""

from argparse import ArgumentParser
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction
from math import ceil
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx
import numpy as np

import gfn_family_square_host as host
from gfn_family_square_frontier import RAW, REFERENCE, RESERVES, SETUP, YEAR, Point, square
from gfn_family_square_host_price import stressed
from gfn_family_square_schedule import make
from gfn_family_square_wave import HEADER_WAVE, metadata
from gfn_five_sources import _replace


# Keep the archived A and C paths. Replace only the obsolete full-grid arm B.
INCLUDE = """
#define SQUARE_SERIAL
namespace square_wave {
using fingerprint::tag;
using fingerprint::inverse128;
}
#include "gfn_family_square_wave.cuh"
"""

FUSED = """
    } else if (arm==1) {
        const auto& plan = plans[panel.bits==40 ? 0 : 1];
        square_wave::Result result_wave{};
        for (U i=0; i<result.passes; ++i) {
            const W t = positions[i];
            const bool sample = Audit && t==panel.sample;
            blockIdx.x = 0;
            square_wave::screen<384>(&t,&plan,&result_wave,wave_records,sample ? keys : nullptr);
            if (sample) {
                const Position p(2*t);
                for (U j=0; j<side+square_wave::cols; ++j) {
                    const Big value = keys[j].value();
                    result.key_hash = digest(result.key_hash,j<side || !value ? value : p.q-value);
                }
            }
        }
        require(!result_wave.errors && result_wave.hits<=capacity,"square wave output");
        out.checks = result_wave.checks;
        out.hits = result_wave.hits;
        for (U i=0; i<out.hits; ++i) {
            const auto h = wave_records[i];
            records[i] = {h.t,h.row,h.col};
        }
"""


def prepare(folder, mask):
    before = process_time()
    data, rows, columns, old_keep = host.prepare(folder, mask)
    (folder/HEADER_WAVE.name).write_text(HEADER_WAVE.read_text())
    body = _replace(host.SOURCE.read_text(), '#include "incumbent.hpp"', '#include <incumbent.hpp>')
    arm = "    } else {\n        const U multiplier = panel.bits==40 ? 1 : 5;"
    body = _replace(body, arm, FUSED+arm)
    body = _replace(body, "Graph graph[2];", INCLUDE+"""
Graph graph[2];
square_wave::Plan plans[2];
square_wave::Hit wave_records[capacity];""")
    load = "    for (auto& g : graph) g.load_plan();"
    body = _replace(body, load, load+"\n    read_items(plans,2);")
    (folder/"benchmark.cpp").write_text(body)
    for multiplier in (1, 5):
        plan = make(mask, 116, True, multiplier == 5)
        data += metadata(plan, rows, columns, multiplier)
    assert plan.keep[0] == 0 and set(plan.keep) < set(old_keep)
    print("All host preparation CPU s", round(process_time()-before, 5))
    return data, rows, columns, old_keep, plan.keep


def audit(binary, prepared, replication, reference):
    data, rows, columns, old_keep, keep = prepared
    counts = {}
    totals = Counter()
    replay = host.invoke(binary, data, columns[0], True, replication)
    for i, panel, _, arm, n, digest, checks, records, _ in replay:
        if not i:
            allowed = set(keep if arm==1 else old_keep)
            assert set(records) == {h for h in reference if h[2] in allowed}
            for t, x, j in records:
                q = 1+(t<<23)
                assert pow(rows[x].key*columns[j], host.N, q) == q-1
            print("40-bit arm, confirmations, complete hit count", arm, checks, len(records))
        else:
            totals[arm] += n
            counts[i, arm] = checks
        if arm==0 or not i and arm==1:
            expected = host.exact(panel, rows, columns, old_keep)
            expected[1] = host.exact(panel, rows, columns, keep)[2]
        assert digest == expected[arm]
    assert totals[1] == totals[2] and len(counts) == 96
    print("High passes A, D, C", [totals[j] for j in range(3)])
    return counts


def measure(binary, prepared, replication, counts):
    data, _, columns, _, _ = prepared
    times = np.zeros((32, 2, 3, 2))
    for i, _, order, arm, _, key, checks, _, seconds in host.invoke(
            binary, data, columns[0], False, replication):
        if i:
            assert not key and checks == counts[i, arm]
            times[i-1, order//3, arm] = seconds
    assert (times > 0).all()
    return times


def compare(times):
    for i, clock in enumerate(("CPU", "wall")):
        runs = times[:,:,:,i]
        windows = runs.sum(axis=1)
        panels = windows.reshape(4, 16, 3).sum(axis=1)
        total = panels.sum(axis=0)
        orders = runs.sum(axis=0)
        print(clock, "A/D/C", total)
        for label, arm in (("D/A", 0), ("D/C", 2)):
            print(label, "pooled, panel, by order, windows faster",
                  total[1]/total[arm], panels[:,1]/panels[:,arm], orders[:,1]/orders[:,arm],
                  sum(windows[:,1]<windows[:,arm]))
        if clock=="CPU":
            worst = max(panels[:,1]/panels[:,0])
            print("Faster than C across panels", all(panels[:,1]<panels[:,2]))
    return Fraction(ceil(worst*10**7), 10**7)


def sensitivity(ratio, *, mixed_scenarios=None):
    rows, columns = square.geometry()
    low, high, terminal = square.proof(rows, columns)
    classes, bottom, top = square.census(rows, columns, low, high)
    suffix = square.N-1
    fees = square.overheads({2: (bottom-suffix, top-suffix, suffix)}, terminal)
    groups = square.coefficients(classes)
    plan = square.crossing(D(1), 1<<38, D(5))
    assert plan.jobs == 1_576_360 and plan.jobs <= 1_576_898
    fixed, _ = square.charges(plan, fees)
    base, steps = square.most_expensive(groups, plan.jobs, square.RATE)
    point = Point(D(83), plan, (fixed+base+steps*square.RATE)/YEAR)
    limit = point.raw_limit(REFERENCE)
    assert point.cost(limit, SETUP) == REFERENCE
    assert round(float(point.cost(RAW*Fraction("1.6171698"), SETUP)), 6) == 93303.392291
    price = point.cost(RAW*ratio, SETUP)
    print("Raw ms, tie ms, retained sensitivity", float(RAW*ratio), float(limit), price<REFERENCE)
    print("Conditional T4 years, difference from reference", float(price), float(price-REFERENCE))
    if price < REFERENCE:
        budget = (REFERENCE-(price-point.base))*YEAR-fixed
        tie = square.threshold(groups, plan.jobs, budget)
        assert stressed(point, RAW*ratio, groups, fees, tie) == REFERENCE
        print("Break-even mixed ms and % slowdown", float(tie), float(100*(tie/square.RATE-1)))
    for factor in ("1.0025", "1.005"):
        value = stressed(point, RAW*ratio, groups, fees, square.RATE*Fraction(factor))
        print("Mixed rate multiple and price", factor, float(value))
    for label, factor in (mixed_scenarios or {}).items():
        mixed = square.RATE*factor
        value = stressed(point, RAW*ratio, groups, fees, mixed)
        tie_raw = RAW*ratio + (REFERENCE-value)*YEAR/(point.late*RESERVES)
        assert stressed(point, tie_raw, groups, fees, mixed) == REFERENCE
        print(label, "mixed ms, conditional years, saving, speedup, screen ratio to tie",
              *(float(v) for v in (mixed, value, REFERENCE-value, REFERENCE/value, tie_raw/RAW)))
    # The fixed five-job shortage bound applies at nominal yield only.
    for density, debit in ((D(1), 5), (D(".99"), 8)):
        scenario = square.crossing(density, 1<<38, D(debit))
        shortage = 3_612_720*Fraction("0.251428611")/(4*(1_622_316-scenario.jobs))
        assert 0 < shortage <= debit
        row = Point(D(83), scenario, Fraction(0))
        bill = stressed(row, RAW*ratio, groups, fees, square.RATE)
        print("Density, shortage bound, years", density, float(shortage), float(bill))
        if density == 1:
            assert bill == price


def main(path, folder):
    prepared = prepare(folder, path)
    _, rows, columns, _, _ = prepared
    reference = host.shallow_reference(rows, columns)
    assert len(reference) == 24_583
    flags = ["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             "-isystem", folder, folder/"benchmark.cpp"]
    checker = folder/"checker"
    run([*flags, "-fsanitize=undefined", "-fno-sanitize-recover=all", "-o", checker],
        check=True, timeout=45)
    panels = [audit(checker, prepared, rep, reference) for rep in (False, True)]
    timer = folder/"timer"
    run([*flags, "-o", timer], check=True, timeout=45)
    times = np.concatenate([measure(timer, prepared, rep, counts)
                            for rep, counts in enumerate(panels)])
    ratio = compare(times)
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        sensitivity(ratio)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable host checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mask", type=Path)
    with TemporaryDirectory() as work:
        main(parser.parse_args().mask, Path(work))
