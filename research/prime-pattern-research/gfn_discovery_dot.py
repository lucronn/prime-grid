"""Compile arithmetic alternatives for the scaled, shifted carry on the five-factor grid."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, localcontext
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory
from unittest.mock import patch

import gfn_discovery_direct_budget as budget
import gfn_discovery_direct_host as host
import gfn_discovery_direct_kernel as kernel
from gfn_discovery_direct_price import ARMS, TRAFFIC, price, retimed, seam
from gfn_five_sources import _replace


ARMS_DOT = {"paired": (), "fixed": (2,), "outputs": (2, 8), "linear": (2, 5, 6, 8),
            "recovery": (5,)}
REFERENCE = dict(entry=294, I=897, F=899, C=475, B=493, idleI=23, idleC=13)


def partial(text, arm):
    """Evaluate one pair linearly and retain the shared products of the others."""
    cases = []
    if arm in ("first", "both"):
        text = _replace(text, "W(I(x[0])*x[1])+W(I(x[2])*x[3])", "W(I(x[2])*x[3])")
        cases.append("(Count==5 && i==0)")
    if arm in ("last", "both"):
        text = _replace(text, "x.common+W(I(x.terms[6])*previous)", "x.common")
        cases.append("(Count==8 && i==6)")
    text = _replace(text, "W total = W(0)-common-W(row.cross);", "W total = W(0)-common;")
    marker = "        const S left = S(U(words[i])+U(row.weight[i+1]));"
    change = """        if (SPLIT) {
            total += W(I(words[i])*row.weight[i])+W(I(words[i+1])*row.weight[i+1]);
            continue;
        }
        total -= W(I(row.weight[i])*row.weight[i+1]);
""".replace("SPLIT", " || ".join(cases))
    return _replace(text, marker, change+marker)


def source(text, arm):
    """Specialize by dot length. Leave the old templates and pinned inputs intact."""
    if arm == "paired":
        return text
    if arm in ("first", "last", "both"):
        return partial(text, arm)
    condition = " || ".join(f"Count=={n}" for n in ARMS_DOT[arm])
    marker = "    W total = W(0)-common-W(row.cross);"
    replacement = """    if constexpr (CONDITION) {
        W sum = 0;
        #pragma unroll
        for (int i=0; i<Count; ++i) sum += W(I(words[i])*row.weight[i]);
        return sum;
    }
""".replace("CONDITION", condition)
    return _replace(text, marker, replacement+marker)


def count_wide(body):
    """Charge wide and low-64 products twice and take the path difference."""
    wide = re.compile(r"^\s*(?:@!?%p\d+\s+)?(?:mad|mul)\.(?:wide\.[su]32|lo\.[su]64)\b")
    lines = body.splitlines()
    doubled = "\n".join(line+"\n"+line if wide.match(line) else line for line in lines)
    assert len(doubled) > len(body)
    with redirect_stdout(None):
        plain = kernel.dispatch.loop_profiles(body, "tile")
        extra = kernel.dispatch.loop_profiles(doubled, "tile")
    return {role: extra[role]-count for role, count in plain.items()}


def compile_arm(folder, arm):
    (folder/kernel.CARRY).write_text(source((kernel.ROOT/kernel.CARRY).read_text(), arm))
    reader = kernel.dispatch.module
    wide = {}

    def measure(*args):
        for name, body, ops in reader(*args):
            if name.startswith("_ZN4ring8pipelineILi"):
                a = int(name.split("ILi")[1][0])
                wide[a] = count_wide(body)
            yield name, body, ops

    with patch.object(kernel.dispatch, "module", measure), redirect_stdout(None):
        paths = kernel.compile_paths(folder, True)
    assert set(wide) == set(paths) == {1, 3}
    for a in paths:
        for key in ("I", "F", "idleI", "idleC"):
            assert paths[a][key] == REFERENCE[key]
    return paths, wide


def compare():
    trace = seam.move(seam.work.make_plan(10, True)[0])
    assert retimed(trace, REFERENCE) == 189218
    worst = Counter()
    for s in kernel.CASES:
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            layout = kernel.setup(folder, s)
            kernel.configure(folder, s, layout, "shift")
            for arm in ("paired", "fixed", "outputs", "linear"):
                paths, wide = compile_arm(folder, arm)
                if arm == "paired":
                    assert paths[1] == paths[3] == REFERENCE
                    control = wide
                for a in paths:
                    counts = paths[a]
                    peak = retimed(trace, counts)
                    extra = {role: wide[a][role]-control[a][role] for role in counts}
                    assert all(n == 0 for role, n in extra.items() if role not in ("C", "B"))
                    surcharge = retimed(trace, {k: n+extra[k] for k, n in counts.items()})-peak
                    assert surcharge == extra["C"]*127+extra["B"]
                    if arm == "linear":
                        assert (extra["C"], extra["B"]) == (37, 37.8125)
                        assert counts["C"] <= REFERENCE["C"]-40 and peak < 189218
                    print("Endpoint, arm, a, entry, C, B, peak, C wide, extra wide, tie",
                          "low" if s == kernel.LOW else "high", arm, a, counts["entry"],
                          counts["C"], counts["B"], peak, wide[a]["C"], surcharge,
                          round((189218-peak)/surcharge, 6) if surcharge else None)
                    worst[arm] = max(worst[arm], peak)
    print("Largest peak per arm", dict(worst))
    return min(worst, key=worst.get), D(str(min(worst.values())))


def replay(arm):
    for s in kernel.CASES:
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            layout = kernel.setup(folder, s)
            plans = kernel.configure(folder, s, layout, "shift")
            host.source(folder)
            control = (folder/kernel.CARRY).read_text()
            fixtures = [host.fixture(p, "shift") for p in plans]
            payload = b"".join(data for data, _ in fixtures)
            for version in ("paired", arm):
                (folder/kernel.CARRY).write_text(source(control, version))
                binary = folder/"check"
                run(["clang++", "-std=c++17", "-O2", "-fsanitize=undefined",
                     "-fno-sanitize-recover=all", "-Wall", "-Wextra", "-Werror",
                     "-I", folder, "-I", kernel.ROOT, kernel.ROOT/host.HOST, "-o", binary],
                    check=True, timeout=30)
                result = run([binary], input=payload, capture_output=True, timeout=15, check=True)
                if version == "paired":
                    reference = result.stdout
                else:
                    assert result.stdout == reference
            words = memoryview(reference).cast("i")
            stride = 11*host.LENGTH+3
            assert len(words) == 2*stride
            for i, (plan, (_, case)) in enumerate(zip(plans, fixtures, strict=True)):
                faults = host.verify(plan, "shift", words[i*stride:(i+1)*stride], *case)
                assert min(faults) > 0
                print("Radix, a, identical digit count and three fault differences",
                      s, plan.a, host.LENGTH, faults)


def damaged_pair():
    # For clean rows the old paired operands fit. Signed wrap on a damaged
    # input before widening is different from linear accumulation modulo 2^64.
    x, y, a, b = 2**31-1, 1, 0, 1
    direct = a*x+b*y
    narrow = (x+b-2**32)*(y+a)-x*y-a*b
    assert direct-narrow == 2**32 and direct == 1
    print("Damaged pair, direct and old", direct, narrow)


def protected_campaigns():
    """Yield fully charged control prices and exposure to internal rate changes."""
    with redirect_stdout(None):
        draws, exports = budget.geometry()
        mixed, primary, retry, fixed = budget.fees()
    year = D(price.YEAR)
    windows = int((D(2)**(price.DEPTH-44)).to_integral_value(rounding=ROUND_CEILING))
    screen = price.EARLY+(windows-(1 << 26))*price.FEE/year
    moment = price.fourth_ceiling(price.LIVE)
    _, m, p = price.V_RATES
    endpoint = (25*price.PLANES+8*price.LANES)*price.STEP/price.WORK
    control_gain = (price.REFERENCE["minimum"]-189218)*price.HALF_WEIGHT-12*price.BARRIER-TRAFFIC
    for (density, jobs, target, cap), check in zip(ARMS, ("112425.140", "113532.915"), strict=True):
        probability = price.PROBABILITY*density*(44+D(windows).ln()/D(2).ln())
        score, starts, _ = price.supply_score(jobs, probability, moment)
        assert score-D("6e-37") >= target > price.supply_score(jobs-1, probability, moment)[0]
        extra = budget.PREMIUM*starts
        nm, np = jobs*mixed, jobs*price.PLAIN+extra*budget.SPAN
        short = D(nm)/33+np/32
        forced = 13959*jobs+683*extra
        inside = (nm+np-short-forced)/(year*10**6)
        base = screen+(jobs*primary+starts*retry+fixed+3*86400+(m*nm+p*np)/1000)/year
        setup = jobs+extra
        imports = D("160.2131")*(318*jobs+extra)
        boundary = (draws+exports)*jobs+1367*extra
        exits = (short+forced)*(D(".5")+endpoint/1000)+forced
        control = (base+(1000*setup+imports+5*boundary+exits)/(1000*year)
                   -inside*(control_gain-141*D(".660279")))
        assert abs(control-D(check)) < D(".001")
        yield density, jobs, starts, score, cap, control, control_gain, inside, boundary


def campaign(peak):
    extra_gain = (189218-peak)*price.HALF_WEIGHT
    year = D(price.YEAR)
    for density, jobs, starts, score, cap, control, control_gain, inside, boundary in protected_campaigns():
        if density == 1:
            print("Gain, additional modeled us", control_gain, extra_gain)
        new = control-inside*extra_gain
        print("Density, jobs, starts, score, protected control, trial, time %, speedup, tie ms",
              density, jobs, starts, round(score, 13), round(control, 6), round(new, 6),
              round(100*(1-new/cap), 6), round(cap/new, 8),
              round(5+(cap-new)*1000*year/boundary, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    winner, cost = compare()
    if winner != "paired":
        replay(winner)
    damaged_pair()
    with localcontext() as context:
        context.prec = 60
        campaign(cost)
