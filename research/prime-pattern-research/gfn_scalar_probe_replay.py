"""Verify the native scalar column comparison, resources, rotation and timing."""

from argparse import ArgumentParser
from contextlib import redirect_stderr, redirect_stdout
from hashlib import sha256
import json
import re

from gfn_dither_replay import positive
from gfn_scalar_probe_t4 import Trial, gfn_t4
from mersenne_guarded_replay import RACE


MANIFEST = "8a5c4cd0047155fb82da8cb50790b8af1e7777ffac519bac2fa500f517434e51"
NAMES = ("reference", "32 array", "shuffle array", "32 scalar", "shuffle scalar")


def measure(report):
    lines = report["trial"].splitlines()
    assert lines[0]=="DEVICE Tesla T4 7.5" and not report["trial_stderr"]
    assert len(lines)==33 and lines[-1]==Trial.success
    attributes = [[] for _ in NAMES]
    for stage in range(4):
        for arm in range(5):
            fields = lines[1+stage*5+arm].split()
            assert fields[:3]==["KERNEL",str(arm),str(stage)]
            regs, local, shared, blocks = map(int,fields[3:])
            assert 0<regs<=255 and local>=0
            assert shared==(16384 if arm in (2,4) else 32768)
            threads = 256 if arm else 512
            rounded = 8*((regs+7)//8)
            assert 0<blocks<=min(1024//threads,65536//shared,65536//(threads*rounded))
            attributes[arm].append((regs,local,blocks))
    assert lines[21]=="VERIFIED 23068672 DAMAGE 1"
    rows = []
    for block,line in enumerate(lines[22:-1]):
        order = "01423" if block<5 else "32410"
        seq = "".join(str((int(arm)+block)%5) for arm in order)
        fields = line.split()
        assert fields[:4]==["MATCH",str(block),seq,"16"] and len(fields)==9
        rows.append(tuple(map(positive,fields[4:])))
    assert 16*sum(map(sum,rows)) <= 1000*positive(str(report["trial_seconds"]))
    return attributes,rows


def native(log, attributes):
    prefixes = ("16dither_transform6detail", "14dither_columns", "14dither_shuffle",
                "18gfn_columns_scalar", "18gfn_shuffle_scalar")
    pattern = (r"Function properties for _ZN(\w+?)7columnsILb([01])ELb([01])E(?:Lb([01])E)?EEv[^\n]*\n"
               r"\s*(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads\n"
               r"[^\n]*Used (\d+) registers,[^\n]*?(\d+) bytes smem")
    seen = set()
    for prefix, wide, inverse, lazy, frame, stores, loads, regs, shared in re.findall(pattern,log):
        arm = prefixes.index(prefix)
        stage = 2*int(inverse)+1-int(wide)
        assert lazy==("" if arm==3 else str(int(stage==3)))
        assert (arm,stage) not in seen
        seen.add((arm,stage))
        assert (int(regs),int(frame))==attributes[arm][stage][:2]
        assert int(shared)==(16384 if arm in (2,4) else 32768)
        assert int(stores)==int(loads)==0
    assert len(seen)==20
    print("All 20 PTXAS frames and register counts match device. Zero spill loads and stores.")


def replay(attempt):
    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name),attempt)
    with redirect_stdout(None), redirect_stderr(None):
        report = gfn_t4.inspect_run(folder,runner)
    digest = sha256(json.dumps(report["source"],sort_keys=True).encode()).hexdigest()
    assert digest == MANIFEST
    attributes,rows = measure(report)
    native(report["build_stderr"],attributes)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    print(attempt,"report",receipt["report_sha256"])
    print("Build/trial/received/idle seconds",*(round(t,3) for t in
          (report["build_seconds"],report["trial_seconds"],receipt["received"]-receipt["started"],
           receipt["released"]-receipt["started"])))
    print("Checks, peak, elapsed, metered CU",len(receipt.get("meter_checks",[])),
          receipt["peak_rate"],round(ledger["elapsed_estimate"],6),ledger["metered"])
    for arm,name in enumerate(NAMES):
        value = sum(row[arm] for row in rows)/len(rows)
        wins = sum(row[arm]<row[0] for row in rows)
        halves = [100*(1-sum(row[arm] for row in part)/sum(row[0] for row in part))
                  for part in (rows[:5],rows[5:])]
        gain = 100*(1-value*len(rows)/sum(row[0] for row in rows))
        print(name,"(regs, local, blocks)",attributes[arm])
        print("mean ms, halves and pooled savings %, wins",*(round(v,7) for v in
              (value,*halves,gain)),wins,"passes",arm>=3 and min(halves)>0 and gain>=1 and wins>=7)
    return report,attributes,rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable receipt assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt")
    replay(parser.parse_args().attempt)
