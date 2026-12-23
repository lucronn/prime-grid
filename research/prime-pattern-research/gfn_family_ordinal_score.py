"""Verify the three linked ordinal implementations and price their paired timings."""

from contextlib import redirect_stdout
from decimal import Decimal, localcontext
from hashlib import sha256
import json
from pathlib import Path
import re
from subprocess import run
import sys
from tempfile import TemporaryDirectory

from gfn_discovery_match_t4 import manifest
from gfn_discovery_middle_reuse_receipt import pooled
from gfn_discovery_signed_middle_receipt import read, assess_rows
from gfn_family_column_middle_t4 import canonical
from gfn_family_column_middle_recount import ORDERS, REVERSED, measurements, recount
import gfn_family_ordinal_link as link
import gfn_family_ordinal_t4 as experiment
import gfn_t4


# The two older timing readers use K for the control and N,B for challengers.
# Map only complete arm fields after validating the original ABR chronology.
TO_READER = dict(A="K", B="N", R="B")


def translate(log, mapping):
    def rename(match):
        return match[1]+mapping[match[2]]
    return re.sub(r"^((?:KERNEL |SETUP |(?:TIMED|BOUNDARY) \d+ ))([A-Z])(?= )",
                  rename,log,flags=re.M)


def assess(trial, report, original):
    assert report["attempt"]!=original["attempt"]
    trial.from_record(report)
    assert report["elf_exit"]==0 and "V13.0.88" in report["version"]
    assert report["dispatch"]==experiment.DISPATCH_DIGEST and report["kernels"]==experiment.EXPECTED
    lines = report["trial"].splitlines()
    assert lines[-19:]==[*canonical(original),trial.success]
    order = tuple(report["order"])
    mapped = tuple("".join(TO_READER[a] for a in row) for row in order)
    assert mapped in (ORDERS, REVERSED)
    log = translate(report["trial"],TO_READER)
    assert translate(log,{v:k for k,v in TO_READER.items()}) == report["trial"]
    log = log.replace(trial.success,"PASS STAGED MIDDLE")
    short = "\n".join(log.splitlines()[:-19]+[trial.success])
    # The unrotated final carry is the warm-up's direct exit. The additional
    # template flag only disambiguates the two address maps in this build.
    build = report["build_stderr"]
    regs = experiment.registers(build)
    converted = re.sub(r"(11direct_exit5carryILi[13])ELb0EEE", r"\1EEE", build)
    with localcontext() as ctx, redirect_stdout(None):
        ctx.prec = 60
        rows = read(dict(report,trial=short,build_stderr=converted),orders=mapped,
                    success=trial.success,reference_end=3196,
                    registers=lambda _: {TO_READER[k]:v for k,v in regs.items()})
        sums = pooled(*rows[:2])
        decimal = assess_rows(*rows,orders=mapped)
        exact = recount(log,mapped,trial_seconds=report["trial_seconds"])
        setup, visits, hot = measurements(log,mapped,report["trial_seconds"])
        for name in ("N","B"):
            ok,ratio,peak,start,fees = exact[name]
            eligible,*quoted = decimal[name]
            assert ok==(eligible and sums[name][2]<sums["K"][2])
            def dec(x):
                return Decimal(x.numerator)/x.denominator
            assert quoted == [dec(ratio),dec(peak),dec(start),tuple(map(dec,fees))]
            assert all(Decimal(v.gpu)==rows[0][r,name][0]*10**6
                       for r,v in enumerate(visits[name],start=2))
    assert all(setup[a]==rows[3][a]*10**6 for a in "KNB")
    assert hot==(min(t for _,t in rows[2])>=74)
    print("All 18 live, cold and initial digests agree. Both clock recounts passed.")
    mhz,temps = zip(*rows[2],strict=True)
    print("Scored MHz, temperatures",min(mhz),max(mhz),min(temps),max(temps))
    for label,arm in TO_READER.items():
        print(label,"GPU, host, inclusive ms",*sums[arm])
    for x,y in (("A","B"),("A","R"),("B","R")):
        a,b = TO_READER[x], TO_READER[y]
        costs = [100*(1-v/u) for u,v in zip(sums[a],sums[b],strict=True)]
        print(x,y,"GPU, host, inclusive saving %",*(f"{c:.8f}" for c in costs))
        for clock in (0,1):
            gains = [100*(1-rows[0][r,b][clock]/rows[0][r,a][clock]) for r in range(2,8)]
            print(("GPU","host")[clock],"paired savings %",*(f"{g:.6f}" for g in gains))
        if x=="A":
            print("Pass, worst ratio, peak, setup, fees",exact[b])
    return {arm:exact[TO_READER[arm]] for arm in "BR"}


def self_test(trial, original):
    """Feed the checks a full synthetic timing record and deliberately corrupt it."""
    from gfn_discovery_middle_reuse_receipt import fixture
    from gfn_family_column_middle_recount import self_test as check_times

    check_times()
    # Reuse just the format of the earlier 34-entry build log.
    sample = fixture()
    src = Path(__file__).with_name("gfn_family_ordinal_t4.py")
    assert src.name==trial.driver
    build = original["build_stderr"].replace("11direct_exit5carryILi1EEE","11direct_exit5carryILi1ELb0EEE")
    build = build.replace("11direct_exit5carryILi3EEE","11direct_exit5carryILi3ELb0EEE")
    # The previous K trial used a different number of registers in the final carry.
    # Generate the timed entries independently of this synthetic parity warm-up.
    build = "\n".join(line for line in build.splitlines() if not any(k in line for k in experiment.EXPECTED))
    for name in experiment.EXPECTED:
        if "8resident" in name:
            regs, smem = 60,0
        elif "reuse_transform" in name:
            regs, smem = 80,17408
        elif "columns" in name:
            regs, smem = 64,32768
        else:
            regs, smem = 43,7168
        build += (f"\nFunction properties for {name}\n"
                  "    0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
                  f"    Used {regs} registers, {smem} bytes smem\n")
    lines = []
    for raw in sample["trial"].splitlines():
        if raw.startswith(("REFERENCE 3197 ", "REFERENCE 4781 ")):
            continue
        if raw.startswith("PARITY KERNEL "):
            raw = next(row for row in original["trial"].splitlines() if row.startswith(raw[:16]))
        raw = re.sub(r"^(KERNEL [KNB] [13]) 64 ",r"\1 60 ",raw)
        raw = re.sub(r"^VERIFIED ([4-7]) ",r"PAIRED \1 ",raw)
        if raw.startswith("PASS "):
            lines.extend(canonical(original))
            raw = trial.success
        lines.append(raw)
    for r,order in enumerate(trial.identity["order"]):
        start = next(i for i,line in enumerate(lines) if line.startswith(f"BEGIN {r} "))
        for j,arm in enumerate(order):
            i = start+2+3*j
            fields = lines[i].split()
            duration = {"A":6000, "B":5940, "R":5970}[arm]
            fields[2] = TO_READER[arm]
            fields[3:5] = [f"{duration:.6f}"]*2
            lines[i] = " ".join(fields)
            lines[i+1] = f"BOUNDARY {r} {TO_READER[arm]} 7.000000 9.000000"
    text = translate("\n".join(lines),{v:k for k,v in TO_READER.items()})
    sample.update(trial=text,build_stderr=build,attempt="synthetic",elf_exit=0,version="V13.0.88",
                  dispatch=experiment.DISPATCH_DIGEST,kernels=experiment.EXPECTED,**trial.identity)
    with redirect_stdout(None):
        result = assess(trial,sample,original)
        assert all(x[0] for x in result.values())
        damaged = [dict(sample,dispatch="stale"),dict(sample,kernels={}),
                   dict(sample,trial=text.replace(canonical(original)[-1],"bad",1)),
                   dict(sample,trial=text.replace("RESTART 3","RESTART 4")),
                   dict(sample,trial=text.replace("TIMED 4 R","TIMED 4 A")),
                   dict(sample,trial=text.replace("KERNEL R 1 60","KERNEL R 1 61"))]
        for bad in damaged:
            try:
                assess(trial,bad,original)
            except (ValueError,RuntimeError,AssertionError):
                continue
            raise AssertionError("missed damaged report")
    print("ABR setup, mapping, paired clocks and six damaged records checked")


def preflight(trial, data, original):
    from gfn_family_column_connected import Trial as prior

    self_test(trial,original)
    for local in (True,False):
        assert trial.build("g++-13",local)==prior.build("g++-13",local)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        check = f"""from ordinal_case import REVERSE
from gfn_family_ordinal_t4 import configuration
t=configuration(REVERSE)
assert t.identity=={trial.identity!r} and t.files=={trial.files!r}
assert t.build('g++-13',True)=={trial.build('g++-13',True)!r}
"""
        run([sys.executable,"-B","-S","-E","-c",check],cwd=folder,check=True,timeout=15)
        link.verify_table(data)
        link.check_mutations(data)
        link.check_endpoints(folder,data)
        link.audit(folder,with_archive=True)


def verify(trial,attempt,original):
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name),attempt)
    budget = json.loads((folder/"budget.json").read_bytes())
    record, = budget["history"]
    assert record["zero_balance"] is True and budget["metered"]==0 and not budget["active"]
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder,runner)
    data = trial.payload()
    assert report["attempt"]==attempt
    assert report["source"]=={k:sha256(v.encode()).hexdigest() for k,v in data.items()}
    print("Attempt, receipt, manifest",attempt,record["report_sha256"],manifest(data))
    print("Build, trial, receipt and release seconds, checks, estimated and billed CU",
          report["build_seconds"],report["trial_seconds"],record["received"]-record["started"],
          record["released"]-record["started"],len(record["meter_checks"]),
          budget["elapsed_estimate"],budget["metered"])
    return assess(trial,report,original)
