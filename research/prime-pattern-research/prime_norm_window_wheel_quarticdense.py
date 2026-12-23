"""Census and conditional end-to-end prices for the wider quartic panels."""

from decimal import Decimal as D, localcontext
from itertools import accumulate
from json import dumps
from pathlib import Path
from random import Random
from subprocess import run

import prime_norm_window_wheel_quarticfifo as fifo
from prime_norm_window_wheel_quarticwide import ENDS, LENGTH, VALUES, layouts, m, q


BINS = LENGTH//q.BIN
REFERENCE = D("137362.43235436326")
EXPECTED = {
    ("native", 4): [14679972, 19696955, 23759541],
    ("native", 5): [19068888, 25623678, 30925390],
    ("native", 6): [20621328, 27682112, 33423953],
    ("shear", 4): [19062936, 25593143, 30870904],
    ("shear", 5): [23844587, 31980785, 38605502],
    ("shear", 6): [25384766, 34067303, 41113432],
}
EXECUTABLE = Path("/tmp")/Path(__file__).stem
CACHE = EXECUTABLE.with_name(EXECUTABLE.name+"-counts.json")


def census(plans):
    keys = list(plans)
    rng = Random(20261220374)
    offsets = [0, LENGTH-1]+rng.sample(range(1, LENGTH-1), 22)
    rows = [" ".join(map(str, [v]+[plans[key].get(v, 0) for key in keys])) for v in VALUES]
    rows.append(" ".join(map(str, offsets)))
    result = run([str(EXECUTABLE)], input="\n".join(rows)+"\n",
                 capture_output=True, text=True, timeout=30, check=True)
    assert not result.stderr
    probes, seen = {}, set()
    bins = {(key, stage): [0]*BINS for key in keys for stage in q.STAGES}
    for line in result.stdout.splitlines():
        words = line.split()
        if words[0] == "probe":
            stage, i, *flags = map(int, words[1:])
            assert len(flags) == len(offsets)
            probes[stage, VALUES[i]] = flags
            continue
        stage, i, plan, *values = map(int, words)
        key = keys[plan]
        v = VALUES[i]
        length = plans[key][v]
        assert (key, v, stage) not in seen
        seen.add((key, v, stage))
        assert len(values) == 2*((length+q.BIN-1)//q.BIN)
        for j, (even, odd) in enumerate(zip(values[::2], values[1::2])):
            available = min(q.BIN, length-j*q.BIN)
            assert 0 <= even <= (available+1)//2 and 0 <= odd <= available//2
            bins[key, stage][j] += even+odd
    assert seen == {(key, v, stage) for key in keys for v, length in plans[key].items()
                    if length for stage in q.STAGES}
    q.verify_probes(offsets, probes, VALUES)
    counts = {}
    for key in keys:
        first, middle, final = [bins[key, stage] for stage in q.STAGES]
        assert all(a >= b >= c for a, b, c in zip(first, middle, final))
        assert [sum(first[:end//q.BIN]) for end in ENDS] == EXPECTED[key]
        counts[key] = final
        print(key, "TF14 total, TF17 prefixes", sum(middle),
              [sum(final[:end//q.BIN]) for end in ENDS])
    return counts


def prices(key, raw, add_us):
    mode, bits = key
    table = D(bits*4*m.SHORT//8)/m.RATE
    primary = m.seconds(m.SHORT, False)*21/24+table
    if mode == "shear":
        primary += D(add_us)/10**6
    replay = m.seconds(m.WIDE, False)*m.additions(m.WIDE)/24
    squares = 4*(q.START+LENGTH-1)-1
    setup = D(2001)+D(raw)/1000+D(4**17)/4_000_000+75*86400+table+D(8*raw)/m.RATE
    return primary, setup+D("1.120")+squares*replay, D("1.080")+D(8)/m.RATE


def reverse(batches, k, ns, charges):
    primary, fixed, handoff = charges
    setup, slope = fifo.publication(k, ns)
    fixed += batches[-1][1]*handoff
    squares = 0
    finish = D(0)
    allowance = D("Infinity")
    for i in reversed(range(len(batches))):
        end, used, _ = batches[i]
        previous = batches[i-1][1] if i else 0
        squares += (used-previous)*(4*(q.START+end*q.BIN-1)-1)
        release = (i+1)*setup+end*slope
        finish = max(finish, fixed+release+squares*primary)
        allowance = min(allowance, (REFERENCE*q.YEAR-fixed-release)/squares-primary)
    assert batches[-1][1] < 2**24
    published = len(batches)*setup+batches[-1][0]*slope
    return (finish/q.YEAR, published/q.YEAR, squares*primary/q.YEAR, fixed/q.YEAR,
            allowance*10**6, squares)


def evaluate(key, raw, counts, ns, add_us, detailed):
    charges = prices(key, raw, add_us)
    prefix = list(accumulate(counts))
    results = []
    for k in range(55, 60):
        choices = fifo.plans(counts, k, ns, 24, charges=charges)
        elapsed, util, rule, batches = min(choices, key=lambda x: x[0])
        timing = reverse(batches, k, ns, charges)
        assert abs(float(timing[0])-elapsed) < 1e-6
        score, _ = fifo.probability(prefix, batches, k)
        end, used, bound = batches[-1]
        fewer = batches[:-1]+[(end, used-1, bound)]
        assert fifo.probability(prefix, fewer, k)[0] < D(".5") <= score
        results.append((elapsed, k, util, rule, batches, timing, score))
    best = min(results, key=lambda x: x[0])
    elapsed, k, util, rule, batches, timing, score = best
    if detailed:
        print(key, "years by depth", [round(r[0], 2) for r in results])
        print("best k, util, rule, releases, slots, score, extra us", k, util, rule,
              len(batches), batches[-1][1], round(score, 12), round(timing[4], 5))
    return best


def compare(inputs):
    for ns, add_us in ((.8, 25), (.8, 0), (.8, 100), (1, 25)):
        detailed = ns == .8 and add_us == 25
        winners = {}
        for key, (raw, counts) in inputs.items():
            if key[0] == "native" and ns == .8 and not detailed:
                winners[key] = native[key]
            else:
                winners[key] = evaluate(key, raw, counts, ns, add_us, detailed)
        if detailed:
            native = {key: value for key, value in winners.items() if key[0] == "native"}
        key = min(winners, key=lambda name: winners[name][0])
        _, k, util, rule, batches, timing, score = winners[key]
        years, publish, gpu, fixed, extra, squares = timing
        best_native = min(value[0] for name, value in winners.items() if name[0] == "native")
        print("winner, ns, us, k, elapsed, native best", key, ns, add_us, k,
              round(years, 5), round(best_native, 5))
        if detailed:
            raw, counts = inputs[key]
            print("raw, TF17 offered, primary ms", raw, sum(counts[:batches[-1][0]]),
                  prices(key, raw, add_us)[0]*1000)
            print("cpu, gpu, fixed, idle years", *(round(y, 6) for y in
                  (publish, gpu, fixed, years-gpu-fixed)))
            print("squares, spare us, saved %, speed", squares, round(extra, 5),
                  round(100*(1-years/REFERENCE), 6), round(REFERENCE/years, 6))
            print("batches", batches)
            fifo.sensitivity(list(accumulate(counts)), batches, k)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        panels = layouts(checks=False)
        histograms = census(panels)
        data = {key: (sum(widths.values()), histograms[key]) for key, widths in panels.items()}
        CACHE.write_text(dumps([[*key, *values] for key, values in data.items()])+"\n")
        compare(data)
