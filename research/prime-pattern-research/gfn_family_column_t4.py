"""Compare the two-slot resident roots with both direct address controls on a free T4."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from itertools import permutations
import json
from math import isfinite
from pathlib import Path
import re
from statistics import mean, median
from subprocess import run
import sys
from tempfile import TemporaryDirectory

import gfn_discovery_parity_t4 as parent
import gfn_t4


DRIVER = Path(__file__).name
SASS = "gfn_discovery_middle_reuse_sass.py"
TABLE = "gfn_family_column.inc"
ORDERS = tuple("".join(p) for p in permutations("KDS"))
ROUNDS = 3
INITIAL_ATTEMPT = "1b316803898241b7b4479669c6079ff4"
INITIAL_REPORT = "22b7e572d4fb2cea026baa325eac84a79a8c017e9174693e896a325b7e104b1a"
INITIAL_MANIFEST = "3ad8a41f70398fbf7d4932cb8d0c463e44d656219e5fef8d889a92435c614f9f"
INITIAL_DRIVER = "d05832bc884ecdc4abe3047fe11f2f19c80887dd503835571a327c2c6ffb65c8"
ARCHIVED = {
    "K1": "d932b8fda8594a3da19891f84428d2691e88e26203fda4e6786c957f16908b21",
    "K3": "296d402c369d0543c5b995f7af6b5d56447b6ded4a08b7c2f30f9c0ef0e8716e",
}


def segment(text):
    from gfn_five_sources import _replace

    # Keep the separate oracle path for mode -1. In all measured paths only
    # the cooperative launch varies. Every path uses the same physical work buffer.
    last = "    verify(ring::pipeline<3>, ring::block_threads, 1, ring::shared_bytes);"
    extra = [last.replace("ring::pipeline<3>", f"ring::{ns}::pipeline<{a}>")
             for ns in ("remapped", "resident") for a in (1,3)]
    text = _replace(text, last, "\n".join([last,*extra]))
    assert text.count("bool cooperative)") == 3
    text = text.replace("bool cooperative)", "int mode)")
    text = text.replace("enqueue(engine, multipliers, count, cooperative);",
                        "enqueue(engine, multipliers, count, mode);")
    start = "    const dim3 columns(256, pair_transform::fields);"
    text = _replace(text, start, """    if (mode < -1 || mode > 2) throw std::invalid_argument("column mode");
    const bool cooperative = mode >= 0;
    const auto one = mode==2 ? ring::resident::pipeline<1> :
                     mode==1 ? ring::remapped::pipeline<1> : ring::pipeline<1>;
    const auto three = mode==2 ? ring::resident::pipeline<3> :
                       mode==1 ? ring::remapped::pipeline<3> : ring::pipeline<3>;
"""+start)
    return _replace(text, "multipliers[i] == 3 ? ring::pipeline<3> : ring::pipeline<1>",
                    "multipliers[i] == 3 ? three : one")


def unit(text):
    from gfn_five_sources import _replace

    text = _replace(text, "#include <cstdio>", "#include <cstdio>\n#include <chrono>")
    text = _replace(text, "void oracle(Buffers engine, bool cooperative)", "void oracle(Buffers engine, int mode)")
    text = _replace(text, "engine,multipliers,2,cooperative", "engine,multipliers,2,mode")
    text = _replace(text, "engine,&multiplier,1,false", "engine,&multiplier,1,-1")
    text = _replace(text, "    oracle(arms[0],false);\n    oracle(arms[1],true);",
                    "    oracle(arms[0],-1);\n    for (int j=0; j<3; ++j) oracle(arms[j],j);")
    text = _replace(text, "arms[j],multipliers,28,j==1", "arms[j],multipliers,28,j")
    text = _replace(text, "20261221951ULL", "20261222373ULL")
    text = _replace(text, '"CRD","CDR","RCD","RDC","DCR","DRC"', ",".join(map(json.dumps,ORDERS)))
    text = _replace(text, "round<6", f"round<{ROUNDS}")
    begin = text.index("                double ms[3]")
    end = text.index("                commit(phase);", begin)
    text = text[:begin]+"""                double ms[3] = {}, wall[3] = {};
                using Clock = std::chrono::steady_clock;
                for (int j=0; j<3; ++j) {
                    // Rotate physical allocations across arms over all six orders.
                    const int arm = order[j]=='K' ? 0 : (order[j]=='D' ? 1 : 2);
                    restore(arms[j],phase);
                    check(cudaDeviceSynchronize());
                    const auto start_time = Clock::now();
                    ms[arm] = count*parity_segment::measure(arms[j],multipliers,count,arm);
                    wall[arm] = std::chrono::duration<double,std::milli>(Clock::now()-start_time).count();
                }
"""+text[end:]
    text = _replace(text, '%.9f %.9f %.9f\\n",', '%.9f %.9f %.9f %.9f %.9f %.9f\\n",')
    text = _replace(text, "ms[0],ms[1],ms[2]);", "ms[0],ms[1],ms[2],wall[0],wall[1],wall[2]);")
    return _replace(text, parent.Trial.success, Trial.success)


def identify(symbol):
    found = re.fullmatch(r"_ZN4ring(8remapped|8resident)?8pipelineILi([13])EEEvPjPKN14pair_transform4BankEPKtPKhPh",
                         symbol)
    if not found:
        raise ValueError("unexpected pipeline "+symbol)
    return {None:"K", "8remapped":"D", "8resident":"S"}[found[1]]+found[2]


def resources(build):
    check = gfn_t4.require
    rows = re.findall(r"Function properties for (\w+)\n\s*(\d+) bytes stack frame, "
                      r"(\d+) bytes spill stores, (\d+) bytes spill loads\n[^\n]*Used (\d+) registers\b([^\n]*)",
                      build)
    check("48640 bytes cmem[3]" in build, "constant capacity")
    check(len(rows)==len({row[0] for row in rows})==build.count("Function properties for ")==12,
          "incomplete native build")
    registers = {}
    for symbol, frame, stores, loads, regs, other in rows:
        check(frame==stores==loads=="0", "stack or spill "+symbol)
        if "pipeline" in symbol:
            check(0 < int(regs) <= 64 and "bytes smem" not in other, "cooperative resources")
            registers[identify(symbol)] = int(regs)
    check(set(registers)=={k+a for k in "KDS" for a in "13"}, "missing pipelines")
    return registers


def native(listing):
    from gfn_discovery_middle_reuse_sass import ROW

    profiles = {}
    for block in listing.split("Function : ")[1:]:
        symbol = block.partition("\n")[0].strip()
        if "pipeline" not in symbol:
            continue
        key = identify(symbol)
        rows = ROW.findall(block)
        if not rows or "EF_CUDA_SM75 " not in block or block.count("/*")!=3*len(rows) or key in profiles:
            raise ValueError("invalid function listing")
        digest, ops, barriers = sha256(), Counter(), Counter()
        for pc,(addr,instruction,low,high) in enumerate(rows):
            if int(addr,16)!=pc*16:
                raise ValueError("noncontiguous disassembly")
            for word in (low,high):
                digest.update(int(word,16).to_bytes(8,"little"))
            line = instruction.strip()
            op = line.split()[int(line.startswith("@"))]
            if op.startswith(("LDS","STS","LDG","STG","LDC")):
                ops[op] += 1
            if op == "BAR.SYNC":
                barriers[line] += 1
        profiles[key] = dict(digest=digest.hexdigest(), instructions=len(rows),
                             ops=dict(ops), barriers=dict(barriers))
    return profiles


class Trial(parent.Trial):
    name = "gfn-family-column-slots"
    identity = dict(calibration=name, orders=list(ORDERS), rounds=ROUNDS, multiplier=484)
    driver = DRIVER
    files = (*parent.Trial.files, DRIVER, SASS, TABLE)
    window = 115
    success = "PASS COLUMN SLOTS"

    @staticmethod
    def payload():
        from gfn_discovery_match_t4 import manifest
        from gfn_discovery_parity_native import MANIFESTS
        from gfn_family_column import combined
        from gfn_five_sources import _replace

        data = parent.Trial.payload()
        gfn_t4.require(manifest(data)==MANIFESTS["parity"], "parity trial drift")
        kernels = combined()
        del kernels["square.cu"]
        data.update(kernels)
        data[parent.SEGMENT] = segment(data[parent.SEGMENT])
        data[parent.UNIT] = unit(data[parent.UNIT])
        data[DRIVER] = Path(__file__).read_text()
        data[SASS] = (gfn_t4.DIR/SASS).read_text()
        line = '        execute("trial", ["./check"])'
        data[gfn_t4.DRIVER] = _replace(data[gfn_t4.DRIVER], line, """
        from gfn_family_column_t4 import native, resources
        report["registers"] = resources(report["build_stderr"])
        execute("sass", ["cuobjdump", "--dump-sass", "check"])
        report["pipelines"] = native(report.pop("sass"))
        require(report["pipelines"].keys()==report["registers"].keys(), "incomplete listing")
"""+line)
        return data


def preflight(data, trial=Trial, *, typed=False):
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
    from gfn_dither_columns_ptx import kernel_bodies
    from gfn_family_column import check_pipelines

    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, text in data.items():
            (folder/name).write_text(text)
        worker = f"""from {Path(trial.driver).stem} import Trial
assert Trial.files == {trial.files!r} and Trial.identity == {trial.identity!r}
assert Trial.build("g++-13",False) == {trial.build("g++-13",False)!r}
"""
        run([sys.executable,"-B","-E","-S","-c",worker],cwd=folder,check=True,timeout=10)
        (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST+DECLARATIONS)
        (folder/"cooperative_groups.h").write_text(STUB)
        run([CLANG,"-std=c++17","-I.","-x","cuda","--cuda-gpu-arch=sm_75",
             "-nocudainc","-nocudalib","-fsyntax-only",parent.UNIT],cwd=folder,check=True,timeout=30)
        kernels = {s:(b,op) for s,b,op in kernel_bodies(folder,f"#include <{parent.UNIT}>\n")}
        assert len(kernels)==12
        check_pipelines(kernels, typed=typed)


def parse(report, head, *, orders=ORDERS, initial=28):
    """Require the complete chronological stream including warmup and all six orders."""
    assert not report["trial_stderr"]
    lines = iter(report["trial"].splitlines())
    assert next(lines) == "DEVICE Tesla T4 7.5 40 1"
    for _ in range(4):
        assert next(lines) == "ORACLE 23068672 2097152 262144"
    assert next(lines) == "WITNESS 1212 1"
    assert next(lines) == "WITNESS 1220 0"
    assert next(lines) == f"CHAIN START {int(head[:29], 2):08X} {initial} 23068672 2097152 7"
    rows, sensors = [], []
    elapsed = [0.0,0.0]
    for cycle in range(ROUNDS):
        for phase in ("MP" if cycle%2==0 else "PM"):
            tag, r, p, mhz, deg = next(lines).split()
            assert (tag,int(r),int(p)) == ("SENSOR",cycle,"MP".index(phase))
            assert 1 <= int(mhz) <= 3000 and 0 <= int(deg) <= 120
            sensors.append((int(mhz),int(deg)))
            count = 33 if phase=="M" else 32
            for part in range(6):
                offset = count*(6*cycle+part)
                start = initial+1+offset
                assert start+count <= len(head)
                triples = head[start:start+count].count("1") if phase=="M" else 0
                order = orders[(part+cycle)%6]
                line = next(lines).split()
                assert line[:8] == f"CHAIN {cycle} {phase} {part} {order} {offset} {count} {triples}".split()
                times = list(map(float,line[8:]))
                assert len(times)==6 and all(0 < t < 10000 and isfinite(t) for t in times)
                for i in range(2):
                    elapsed[i] += sum(times[3*i:3*i+3])
                if cycle:
                    rows.append((phase,order,[1000*t/count for t in times]))
    assert list(lines) == ["CHAIN END 36 594 576 72", Trial.success]
    assert max(elapsed) <= 1000*report["trial_seconds"] <= 1000*Trial.window
    return rows, sensors


def compare(rows):
    promote = {"D":True,"S":True}
    for phase in "MP":
        group = [(order,times) for label,order,times in rows if label==phase]
        assert len(group)==12
        for start,clock in ((0,"GPU"),(3,"wall")):
            times = [{a:t[start+i] for i,a in enumerate("KDS")} for _,t in group]
            print(phase,clock,"mean microseconds per step",
                  {a:round(mean(t[a] for t in times),4) for a in "KDS"})
            for x,y in ("KD","KS","DS"):
                delta = [t[x]-t[y] for t in times]
                splits = [delta[:6],delta[6:]]
                for earlier in (True,False):
                    splits.append([d for (order,_),d in zip(group,delta,strict=True)
                                   if (order.index(y)<order.index(x))==earlier])
                assert all(len(s)==6 for s in splits)
                worst, wins = min(map(mean,splits)), sum(d>0 for d in delta)
                print(x+"-"+y,"mean, median, smallest subgroup mean, wins",
                      *(round(n,4) for n in (mean(delta),median(delta))),round(worst,4),wins)
                promote[y] &= mean(delta)>0 and worst>0 and wins>=9
                if x=="K":
                    promote[y] &= mean(delta)>=30
    return promote


def assess(report, header):
    from gfn_discovery_parity_receipt import check_header

    assert report["registers"] == resources(report["build_stderr"])
    assert report["sass_exit"]==0 and report["registers"].keys()==report["pipelines"].keys()
    print("Registers",report["registers"])
    byte_match = True
    for key, data in sorted(report["pipelines"].items()):
        counts = data["ops"]
        assert all(data["barriers"][f"BAR.SYNC 0x{n}, 0x200"]==2 for n in (1,2))
        assert counts["STG.E.U8.SYS"] == 1
        loads = counts["LDG.E.U8.SYS"]
        if report["attempt"] == INITIAL_ATTEMPT and key in ("S1", "S3"):
            # Preserve the observed failure without relaxing the four-load check on later runs.
            assert loads == 20
            print(key, "byte-load mismatch, expected 4 LDG.E.U8.SYS sites, observed", loads)
            byte_match = False
        else:
            assert loads == 4
        print(key,"native sites, 128-bit LDG and LDS, hash",data["instructions"],
              counts.get("LDG.E.128.SYS",0),sum(v for k,v in counts.items()
                  if k.startswith("LDS") and ".128" in k),data["digest"])
    matched = True
    for key, expected in ARCHIVED.items():
        actual = report["pipelines"][key]["digest"]
        if actual != expected:
            matched = False
            direct = "D"+key[1]
            print(key, "instruction digest mismatch, archived", expected, "measured", actual)
            print(direct, "matches archived", key, report["pipelines"][direct]["digest"] == expected)
    # check_header also prints the step counts for the longer parent experiment.
    with redirect_stdout(None):
        head = check_header(header)
    rows,sensors = parse(report,head)
    print("Clock MHz and temperature",sensors)
    decision = compare(rows)
    promotion = {arm: ok and matched and byte_match for arm, ok in decision.items()}
    print("K binary match", matched, "byte loads match", byte_match, "timing gate", decision)
    print("Promotion", promotion)
    return promotion


def check_sources(report, receipt_digest, data):
    """The archived worker predates this verifier. Regenerate every other input."""
    hashes = {name: sha256(text.encode()).hexdigest() for name, text in data.items()}
    if report["attempt"] == INITIAL_ATTEMPT:
        gfn_t4.require(receipt_digest == INITIAL_REPORT, "initial column report changed")
        gfn_t4.require(report["source"][DRIVER] == INITIAL_DRIVER, "initial column driver changed")
        hashes[DRIVER] = INITIAL_DRIVER
        manifest = sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()
        gfn_t4.require(manifest == INITIAL_MANIFEST, "initial column manifest changed")
        print("Initial source manifest", manifest, "archived driver", INITIAL_DRIVER)
    gfn_t4.require(report["source"] == hashes, "column sources changed")


def verify(attempt):
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name),attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] and ledger["metered"]==0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder,runner)
    data = Trial.payload()
    check_sources(report, entry["report_sha256"], data)
    print("Released attempt, digest",folder.name,entry["report_sha256"])
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"],report["trial_seconds"],entry["released"]-entry["started"],
          len(entry["meter_checks"]),ledger["elapsed_estimate"],ledger["metered"])
    return assess(report,data["parity_schedule.h"])


def main():
    if "--remote" in sys.argv:
        return gfn_t4.main(Trial,__doc__)
    if not __debug__:
        raise RuntimeError("enable verification checks")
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
    print("Source manifest",digest)
    preflight(data)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(digest==args.run,"column sources changed")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        return verify(report["attempt"])


if __name__ == "__main__":
    main()
