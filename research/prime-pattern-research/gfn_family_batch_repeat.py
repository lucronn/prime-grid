"""Separate changes to the middle kernel, root addresses and job batch size."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
from itertools import permutations
import json
from math import isfinite, prod
from pathlib import Path
from random import Random
from statistics import mean, median
from subprocess import run
import sys
from tempfile import TemporaryDirectory

import gfn_family_batch as first
import gfn_t4


DRIVER = Path(__file__).name
SASS = "gfn_discovery_middle_reuse_sass.py"
PARENT = "4e3371a36ef276a99ef794266b0e05782a72a5073bcc91556db5690f2b252918"
WARM = ("KGAJ", "GJKA", "JAGK", "AKJG")


def order_panel():
    # Each half contains six complete reversal pairs. The parity of a
    # permutation is unchanged by reversing four elements.
    rng = Random(202612221753)
    groups = [[],[]]
    for seq in permutations("KGAJ"):
        parity = sum(a>b for j,b in enumerate(seq) for a in seq[:j])%2
        groups[parity].append("".join(seq))
    for half in groups:
        rng.shuffle(half)
        assert all(half.count(row[::-1]) == 1 for row in half)
        for i in range(4):
            assert all(sum(row[i] == ch for row in half) == 3 for ch in "KGAJ")
    return tuple(groups[0]+groups[1])


ORDERS = order_panel()


def private_fields():
    from gfn_discovery_parity_grid import HIGH, LOW, PRIMES, RATIO, T, VARIABLE

    groups = []
    for j in range(8):
        values = [VARIABLE[k] for k in (j,15-j,16+j,31-j,32+j)]
        s = prod(values)
        assert LOW <= s*580 <= HIGH and RATIO*580**2*s <= T
        groups.append(values+list(PRIMES[:6]))
    assert len(set.union(*map(set,groups))) == 46
    return "constexpr unsigned private_fields[88] = {\n"+",\n".join(
        ", ".join(map(str,group)) for group in groups)+"\n};\n"


def unit(text):
    from gfn_five_sources import _replace

    old = 'constexpr char orders[4][5] = {"KGID", "GDKI", "DIGK", "IKDG"};'
    panel = ", ".join(json.dumps(x) for x in WARM+ORDERS)
    text = _replace(text,old,"constexpr char orders[28][5] = {"+panel+"};")
    text = _replace(text,"round < 16","round < 24")
    text = _replace(text,"orders[(round+4)%4]","orders[round+4]")
    text = _replace(text,"0x15300u+common","0x6c705a21u+common")
    text = _replace(text,"mode=='D' ? i : bank","mode=='J' ? i : bank")
    begin = text.index("        if (mode != 'G')")
    end = text.index("        require(valid()",begin)
    text = text[:begin]+"""        for (U i = 0; i < fields; ++i)
            require(row[i].offset == i*16384 && row[i].bank == i,"invalid single-job dispatch");
"""+text[end:]
    text = text.replace("common == 11 ? same_fields : mixed_fields",
                        "common == 11 ? same_fields : (common == 9 ? mixed_fields : private_fields)")
    text = _replace(text,"        const int span = arm == 'G' ? 512 : 8;\n","")
    text = _replace(text,"kernels::batch<<<dim3(span,planes,512/span),256>>>(work,banks);",
                    """if (arm == 'A') {
                    for (int j = 0; j < jobs; ++j) {
                        kernels::batch<<<dim3(512,fields),256>>>(
                            work+j*stride,banks+(common==11 ? 0 : j*fields));
                    }
                } else {
                    kernels::batch<<<dim3(512,planes),256>>>(work,banks);
                }""")
    text = _replace(text,"pass.run(9);\n        pass.run(11);",
                    "pass.run(11);\n        pass.run(9);\n        pass.run(6);")
    return _replace(text,first.Trial.success,Trial.success)


def native(listing):
    from gfn_discovery_middle_reuse_sass import _profile

    results = {}
    for name in ("middle", "batch"):
        symbol = f"_ZN14pair_transform6detail{len(name)}{name}EPjPKNS_4BankE"
        block, = [s for s in listing.split("Function : ")[1:] if s.partition("\n")[0].strip() == symbol]
        results[name] = _profile(block)
    return results


class Trial(first.Trial):
    name = "gfn-family-batch-independent"
    driver = DRIVER
    files = (*first.Trial.files, DRIVER, SASS)
    identity = dict(calibration=name, orders=list(ORDERS), jobs=first.JOBS, repeats=first.REPEATS)
    window = 120
    success = "PASS FAMILY SINGLE"

    @staticmethod
    def payload():
        from gfn_discovery_match_t4 import manifest
        from gfn_discovery_middle_reuse_t4 import instrument
        from gfn_five_sources import _replace

        data = first.Trial.payload()
        gfn_t4.require(manifest(data) == PARENT,"parent batch sources changed")
        data[first.UNIT] = unit(data[first.UNIT])
        data[first.FIXTURES] += private_fields()
        data[DRIVER] = Path(__file__).read_text()
        data[SASS] = (gfn_t4.DIR/SASS).read_text()
        data[gfn_t4.DRIVER] = _replace(instrument(data[gfn_t4.DRIVER]),
            "from gfn_discovery_middle_reuse_sass import summarize",
            "from gfn_family_batch_repeat import native as summarize")
        return data


def contrast(rows, control, candidate, index):
    delta = [r[control][index]-r[candidate][index] for r in rows]
    groups = [delta[:12],delta[12:]]
    for earlier in (True,False):
        groups.append([x for x,o in zip(delta,ORDERS,strict=True)
                       if (o.index(candidate)<o.index(control)) == earlier])
    assert all(len(g)==12 for g in groups)
    wins = sum(x>0 for x in delta)
    return mean(delta),median(delta),min(map(mean,groups)),wins


def assess(report):
    lines = iter(report["trial"].splitlines())
    elapsed = 0
    assert not report["trial_stderr"]
    print("Native profiles",report.get("middle",report.get("disassembly_error")))
    for symbol in "KI":
        tag, arm, regs, shared, local, active = next(lines).split()
        assert (tag,arm) == ("RESOURCE",symbol) and 0 < int(regs) <= 85
        assert (int(shared),int(local)) == (17408,0) and int(active) >= 3
        print("Kernel label, registers, resident blocks",symbol,regs,active)
    gates = {arm:True for arm in "AGJ"}
    grouping = True
    for shared in (11,9,6):
        tag, fields, distinct, count, ms = next(lines).split()
        assert (tag,int(fields),int(distinct),int(count)) == (
            "FIXTURE",shared,shared+8*(11-shared),first.JOBS*first.STRIDE)
        assert 0 < float(ms) < 1e5
        elapsed += float(ms)
        rows = []
        for r, order in enumerate(WARM+ORDERS,-4):
            row = {}
            for arm in order:
                tag, fields, idx, label, gpu, host = next(lines).split()
                assert (tag,int(fields),int(idx),label) == ("TIME",shared,r,arm)
                elapsed += float(host)
                row[arm] = tuple(1000*float(v)/(first.JOBS*first.REPEATS) for v in (gpu,host))
                assert all(0 < x < 1e5 and isfinite(x) for x in row[arm])
            if r >= 0:
                rows.append(row)
        for index, clock in enumerate(("GPU","host")):
            print(shared,clock,"us/job", {a:round(mean(row[a][index] for row in rows),4) for a in "KAGJ"})
            for arm in "AGJ":
                value, center, worst, wins = contrast(rows,"K",arm,index)
                gates[arm] &= value >= 30 and worst > 0 and wins >= 18
                print(arm,"mean, median, worst group, wins",round(value,5),round(center,5),round(worst,5),wins)
            gain = contrast(rows,"A","G",index)[0]
            grouping &= gain >= 10
            print("G minus A savings, G minus J savings in us",round(gain,5),
                  round(contrast(rows,"J","G",index)[0],5))
    assert elapsed <= 1000*report["trial_seconds"] and list(lines)==[Trial.success]
    print("Gate, incremental 10 us for G",gates,grouping)
    return gates,grouping


def verify(attempt):
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name),attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder,runner)
    assert report["source"] == {k:sha256(v.encode()).hexdigest() for k,v in Trial.payload().items()}
    print("Released attempt, digest",folder.name,entry["report_sha256"])
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"],report["trial_seconds"],entry["released"]-entry["started"],
          len(entry["meter_checks"]),ledger["elapsed_estimate"],ledger["metered"])
    return assess(report)


def preflight(data):
    first.preflight(data)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for key, text in data.items():
            (folder/key).write_text(text)
        worker = f"""from gfn_family_batch_repeat import Trial, native
from gfn_discovery_middle_reuse_sass import _profile
assert Trial.files == {Trial.files!r}
assert Trial.identity == {Trial.identity!r}
assert Trial.build("g++-13",False) == {Trial.build("g++-13",False)!r}
"""
        run([sys.executable,"-B","-E","-S","-c",worker],cwd=folder,check=True,timeout=10)
    assert len(set(ORDERS)) == 24
    assert data[first.UNIT].count("kernels::batch<<<") == 2
    print("Second worker, all orderings and single/batch launch sites verified")


def main():
    if "--remote" in sys.argv:
        return gfn_t4.main(Trial,__doc__)
    if not __debug__:
        raise RuntimeError("Enable source and timing checks")
    cli = ArgumentParser(description=__doc__,allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--status",action="store_true")
    mode.add_argument("--run",metavar="MANIFEST")
    mode.add_argument("--verify",metavar="ATTEMPT")
    args = cli.parse_args()
    if args.status:
        return gfn_t4.main(Trial,__doc__)
    if args.verify:
        return verify(args.verify)
    from gfn_discovery_match_t4 import manifest

    data,_ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Manifest",digest)
    preflight(data)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(args.run==digest,"repeat sources changed after preflight")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        return verify(report["attempt"])


if __name__ == "__main__":
    main()
