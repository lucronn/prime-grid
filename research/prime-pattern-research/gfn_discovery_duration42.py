"""Retrospective mixed-step duration sensitivity on the fixed 42-bit budget.

The 1,584-step windows concatenate repeated short calls within a single T4
receipt, skipping other arms and plain phases. They overlap and do not
measure a continuous run. This audit changes no campaign rate or workload.
"""

from decimal import Decimal as D, localcontext
from hashlib import sha256
import json
from typing import NamedTuple

from flint import ctx

from gfn_discovery import INTERVALS, MIXED
from gfn_discovery_joint_receipt import groups
from gfn_discovery_match_rates import PAIRED, V_RATES
from gfn_discovery_resident_price import STEPS, baseline, blocks
from gfn_ring_materialization import ARCHIVE
from mersenne_guarded_replay import RACE


SLICED = {
    "warp-variants-four": ("3842d64da95c40868804786802073be0",
                           "27c8eddae941c09ad999cb88dca23667c49f90c5367cfb4e56aaf484754194df"),
    "warp-variants-one": ("dd14705dcf864d969092502ddcd4f497",
                          "f575e52dd88596999f9932303c3d8cc890270393496f6fc0183bb8c2c2d83fb8"),
    "ring-sustained-four": ARCHIVE["four"],
    "ring-sustained-one": ARCHIVE["one"],
    "discovery-match-four": ("debfa9f4fddd4893b8a94d3d94bba0f7",
                             "f6a4f7514d168941e7636d831ba45e92561915d1a6d4abc536f4e3309b70b9d3"),
    "discovery-match-one": ("6587c57e97c74d9baa946f6a452a47c4",
                            "1b9cb278f82d6a1b70269b446f783648cd57bca0b7bd8ed5f3f7fb33f1ffb159"),
    "discovery-ordinary-four": ("7540f41ddb234aeeb9f51426a0400f13",
                                "7f9eb6d587508a89a5397fa86dc96669045d17c15496bbc268608fa9f7e2752a"),
}
TIMED = {
    "discovery-joint-538": ("a48dec32b49b4a28af9730f3938977cb",
                            "f845b07ec431d01a0afe33541b78ac94737dba85d1a8bd8e7006bbcc1279b9e9"),
    "discovery-joint-484": ("1d961654afbc453f9eb3b9c95bbeb4d7",
                            "1f95a1adcf07b8a56310631836ecac1a47907065e3965a66ed67f258002b87c8"),
    "discovery-preheat-484": ("335d60e406e24de2b0915026aa6afd1e",
                              "7da4933073381ce27427d63d57340e9d7d8b97ff03d7e5324d63f633ab93b1e2"),
    "discovery-signed-middle-484": ("8b4f8f7135a74b1fba75eb81dab7c15e",
                                    "9cddde3eebe3bbe2d23b8247b537d0f0966ff9855278487febddd24f86a55dee"),
    "discovery-resident-484": ("f6b7c59557104097831b63d9e4b659dc",
                               "fa68c51805d987b8d1c43476eb1398fc3345d671280d549454205c9178d511a2"),
    "discovery-cadence-four": ("da27526b9c6e43198f6df4a8f4df0b01",
                               "fbb1871da47c886c0062cff1177a1500718243f466068579b40611956f798663"),
}
BLOCK = 396


def records(name, pin):
    attempt, digest = pin
    raw = (RACE/("cuda-gfn-"+name)/attempt/"report.json").read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError("Unexpected timing archive for "+name)
    return [line.split() for line in json.loads(raw)["trial"].splitlines()]


class Rates(NamedTuple):
    p: D
    q: D
    fast: D
    # Only the three discovery comparisons supply standard parity S (then R)
    # and its V comparator. The earlier variants have no Q duplicate.
    s: D
    v: D


def average(rows):
    return Rates(*(sum(column)/len(rows) for column in zip(*rows, strict=True)))


def paired_peak(rows):
    return max(max(row.p, row.q) for row in rows)


def mixed_slices(name, pin):
    variant = name.startswith("warp-variants")
    tag, parts, warm, cycles = ("SLICE", 6, 4, 12) if variant else ("CROSS", 12, 14, 20)
    source = records(name, pin)
    starts = [i for i, row in enumerate(source) if row[0] == "REPLAY" and row[2] == "0"]
    slices = []
    for cycle, start in zip(range(cycles), starts, strict=True):
        assert source[start][:4] == ["REPLAY", str(cycle), "0", str(BLOCK)]
        for part in range(parts):
            row = source[start+part+1]
            assert row[:2] == [tag, str(part)] and int(row[3])*parts == BLOCK
            assert len(row) == (7 if variant else 8)
            first, p, third = map(D, row[4:7])
            q = p if variant else D(row[7])
            sample = Rates(p, q, min(p, q), first, third)
            assert all(t.is_finite() and t > 0 for t in sample)
            slices.append(sample)
        assert source[start+parts+1] == ["MATCH", str(cycle), "0"]
    rounds = [average(slices[i:i+parts]) for i in range(0, len(slices), parts)]
    width = MIXED*parts//BLOCK
    assert width*BLOCK == MIXED*parts
    windows = [average(slices[i:i+width]) for i in range(len(slices)-width+1)]
    assert len(windows[warm*parts:]) == 25
    return rounds, rounds[warm:], windows, windows[warm*parts:]


def legacy_samples(rounds):
    """Original transfer() uses each half's means and column-wise peaks."""
    assert len(rounds) == 6
    for half in (rounds[:3], rounds[3:]):
        yield average(half)
        yield Rates(*map(max, zip(*half, strict=True)))


def ratios(rows):
    return max(r.s/r.fast for r in rows), max(r.s/r.v for r in rows)


def sliced_rates():
    old, rolling = [], []
    scored, all_windows = [], []
    nominal, cold, absolute_s = D(0), D(0), D(0)
    for name, pin in SLICED.items():
        rounds, kept, windows, rated = mixed_slices(name, pin)
        nominal = max(nominal, paired_peak(kept))
        cold = max(cold, paired_peak(rounds))
        scored.extend(rated)
        all_windows.extend(windows)
        if name.startswith("discovery"):
            old.extend(legacy_samples(kept))
            rolling.extend(rated)
            absolute_s = max(absolute_s, *(r.s for r in rounds))
        print(name, "scored windows, peak P/Q scored and including warmup",
              len(rated), round(paired_peak(rated), 9), round(paired_peak(windows), 9))
    assert len(scored) == 175 and len(rolling) == 75 and nominal == PAIRED[0]
    sf, sv = ratios(old)
    assert round(sf*nominal, 12)+D("1e-12") == blocks.RATES[0]
    assert round(sv*V_RATES[0], 9) == D("5.351883893")
    new_sf, new_sv = ratios(rolling)
    print("396-step P/Q peaks scored and including warmup", nominal, cold)
    print("1584-step P/Q and per-slice minimum peaks, scored then including warmup",
          *(round(v, 12) for data in (scored, all_windows)
            for v in (paired_peak(data), max(row.fast for row in data))))
    print("S/F and S/V ratios, historical then rolling",
          *(round(v, 15) for v in (sf, sv, new_sf, new_sv)))
    return (paired_peak(scored), paired_peak(all_windows), cold,
            max(sf, new_sf), max(sv, new_sv), absolute_s)


def interval_rates():
    """Keep the failed first 484 run, both clocks and all K preheat observations."""
    grouped, single, cadence, absolute = D(0), D(0), D(0), D(0)
    for name, pin in TIMED.items():
        readings, preheat = {}, []
        for row in records(name, pin):
            if row[0] == "PREHEAT" and row[2] == "K":
                assert int(row[4]) == MIXED
                preheat.append(D(row[-1]))
            if row[0] != "TIMED":
                continue
            if len(row) == 9:
                if row[2] != "0":
                    continue
                assert int(row[4]) == MIXED
                arm = row[3]
            else:
                assert len(row) == 6
                arm = row[2]
            gpu, host = map(D, row[-3:-1])
            assert all(t.is_finite() and t > 0 for t in (gpu, host))
            assert int(row[1]) == len(readings.setdefault(arm, []))
            readings[arm].append((gpu, host))
        if name == "discovery-cadence-four":
            assert len(readings["S"]) == len(readings["V"]) == 6
            cadence = max(s[i]/v[i] for s, v in zip(readings["S"], readings["V"], strict=True)
                          for i in range(2))
            continue
        assert len(preheat) == (6 if name == "discovery-preheat-484" else 0)
        k = readings["K"]
        assert len(k) == 8
        peak = max([max(pair) for pair in k]+preheat)/MIXED
        absolute = max(absolute, peak)
        scored = k if "S" in readings else k[2:]
        print(name, "scored GPU mean, peak including host and warmup",
              round(sum(pair[0] for pair in scored)/len(scored)/MIXED, 9), round(peak, 9))
        if "S" in readings:
            s = readings["S"]
            assert len(s) == 8
            for i in range(2):
                single = max(single, *(a[i]/b[i] for a, b in zip(k, s, strict=True)))
                for group in groups(0).values():
                    grouped = max(grouped, sum(k[j][i] for j in group)/sum(s[j][i] for j in group))
    assert round(grouped*blocks.RATES[0], 15) == blocks.K_RATES[0]
    print("K/S grouped and individual, direct cadence S/V",
          *(round(x, 15) for x in (grouped, single, cadence)))
    return grouped, single, cadence, absolute


def audit():
    if not __debug__:
        raise RuntimeError("Enable timing and campaign assertions")
    scored, inclusive, cold, sf, sv, peak_s = sliced_rates()
    grouped, single, cadence, peak_k = interval_rates()
    case, bills = baseline(D(1))
    total = max(bills)
    k = blocks.K_RATES[0]
    slope = D(case.jobs*STEPS[0])/blocks.rates.YEAR_MS
    threshold = k-total/(100*slope)
    print("Nominal jobs, mixed K steps per primary, T4-years, K ms/step",
          case.jobs, STEPS[0], round(total, 6), k)
    print("One-percent savings K ceiling and required ms per interval",
          round(threshold, 12), round((k-threshold)*MIXED, 9))

    def rate(paired, ratio):
        standard = max(peak_s, paired*sf, V_RATES[0]*max(sv, cadence))
        return max(peak_k, standard*ratio)

    def scenario(label, mixed):
        saving = slope*(k-mixed)
        print(label, "K ms/step, T4-years, saved years, saved %",
              round(mixed, 12), round(total-saving, 6), round(saving, 6), round(100*saving/total, 7))
        return saving

    print("Retrospective sensitivity only. Other charges including retries stay fixed.")
    steady = rate(scored, grouped)
    gain = scenario("Scored P/Q windows", steady)
    scenario("Scored P/Q with worst single K/S", rate(scored, single))
    loss = scenario("Warmup-inclusive peak P/Q applied throughout", rate(inclusive, grouped))
    # Hypothetical pooled startup allowance, not an observed restart frequency.
    # Replace an equal number of steady steps at the historical K/P transfer.
    startup_steps = 14*BLOCK*INTERVALS
    startup = cold*k/PAIRED[0]
    blended = steady+(startup-steady)*startup_steps/STEPS[0]
    net = scenario("14 cold blocks per span", blended)
    print("Startup debit T4-years", round(gain-net, 6))
    assert 0 < net < gain and loss < 0


if __name__ == "__main__":
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        audit()
