"""Rebuild the pilot and test a fixed dispatch order and typed column preload on a free T4."""

from argparse import ArgumentParser
import base64
from contextlib import redirect_stdout
from hashlib import sha256
import json
import lzma
from pathlib import Path
import sys

import gfn_family_column_t4 as pilot
import gfn_t4


DRIVER = Path(__file__).name
ORDERS = pilot.ORDERS[::-1]
INITIAL = 52
SEED = 20261222641
SWITCH = "COLUMN_PILOT"
LENGTH = 24320


def typed_copy(text):
    from gfn_five_sources import _replace

    return _replace(text, """#ifdef __clang__
        __builtin_memcpy(dst.first+2*lane,src.first+2*lane,16);
#else
        memcpy(dst.first+2*lane,src.first+2*lane,16);
#endif""", """        dst.first[2*lane] = src.first[2*lane];
        dst.first[2*lane+1] = src.first[2*lane+1];""")


def fixed_dispatch(text):
    """Make table placement independent of the order in which ptxas emits symbols."""
    from gfn_family_column import TABLE, MAPPED_TABLE
    from gfn_five_sources import _replace

    original, rest = text.split("namespace ring::remapped {")
    direct, staged = rest.split("namespace ring::resident {")
    original = original.replace("dispatch_words[blocks]", "dispatch_words[2][blocks]")
    original = _replace(original, f'#include "{TABLE}"', f'''{{
#include "{TABLE}"
,
#include "{MAPPED_TABLE}"
}}''')
    original = _replace(original, "sizeof(dispatch_words)==24320", "sizeof(dispatch_words)==48640")
    original = _replace(original, "dispatch_words[id]", "dispatch_words[0][id]")
    direct = direct[:direct.index("alignas(32)")] + "#endif\n" + direct[direct.index("struct Column"):]
    direct = _replace(direct, "dispatch_words[id]", "dispatch_words[1][id]")
    staged = _replace(staged, "using remapped::dispatch_words;\nstatic_assert(sizeof(dispatch_words)==24320);", "")
    assert staged.count("dispatch_words[id]") == 2
    return (original + "namespace ring::remapped {" + direct + "namespace ring::resident {"
            + staged.replace("dispatch_words[id]", "dispatch_words[1][id]"))


def fresh_unit(text):
    from gfn_five_sources import _replace

    original = ",".join(map(json.dumps, pilot.ORDERS))
    text = _replace(text, original, ",".join(map(json.dumps, ORDERS)))
    text = _replace(text, "20261222373ULL", f"{SEED}ULL")
    text = _replace(text, "multipliers[33]", f"multipliers[{INITIAL}]")
    text = _replace(text, "i<28;", f"i<{INITIAL};")
    text = _replace(text, "prefix = (prefix<<1)|bit;", "if (i<28) prefix = (prefix<<1)|bit;")
    text = _replace(text, "multipliers,28,j", f"multipliers,{INITIAL},j")
    text = _replace(text, "START %08X 28 ", f"START %08X {INITIAL} ")
    return _replace(text, "exponent_bits[29+offset+i]", f"exponent_bits[{INITIAL+1}+offset+i]")


def capture(execute, report, label, executable):
    """Archive both native instruction listings and the actual linked CUDA module."""
    folder = gfn_t4.DIR
    execute(label+"_sass", ["cuobjdump", "--dump-sass", executable])
    execute(label+"_elf", ["cuobjdump", "--extract-elf", "all", executable])
    modules = []
    for path in folder.glob("*.cubin"):
        raw = path.read_bytes()
        if b".text._ZN4ring8pipeline" in raw:
            modules.append(raw)
        # Keep old and new module extraction in disjoint file sets.
        path.rename(path.with_suffix("."+label))
    gfn_t4.require(len(modules) == 1, "expected one pipeline image")
    listing = report.pop(label+"_sass").encode()
    report[label+"_image"] = base64.b64encode(
        lzma.compress(listing+b"\0"+modules[0], preset=3)).decode()
    return pilot.native(listing.decode())


def build_both(execute, report, command):
    # Keep the reference executable separate. Never run the old pilot a second time.
    old = command.copy()
    old[old.index("-o")+1] = "reference"
    old.append("-D"+SWITCH)
    execute("reference_build", old)
    capture(execute, report, "reference", "reference")
    execute("build", command)
    profiles = capture(execute, report, "repeat", "check")
    pilot.resources(report["build_stderr"])
    for key, expected in pilot.ARCHIVED.items():
        gfn_t4.require(profiles[key]["digest"] == expected, "control changed")
    for profile in profiles.values():
        gfn_t4.require(profile["ops"]["LDG.E.U8.SYS"] == 4, "unexpected byte loads")


class Trial(pilot.Trial):
    name = "gfn-family-column-repeat"
    identity = dict(calibration=name, orders=list(ORDERS), rounds=pilot.ROUNDS,
                    multiplier=484, seed=SEED, initial=INITIAL)
    driver = DRIVER
    files = (*pilot.Trial.files, DRIVER)

    @staticmethod
    def payload():
        from gfn_family_column import HEADER, rounded

        data = pilot.Trial.payload()
        for name, transform in ((HEADER, fixed_dispatch), (rounded.LAYOUT, typed_copy),
                                (pilot.parent.UNIT, fresh_unit)):
            source = data[name]
            data[name] = f"#ifdef {SWITCH}\n{source}\n#else\n{transform(source)}\n#endif\n"
        data[DRIVER] = Path(__file__).read_text()
        worker = data[gfn_t4.DRIVER]
        begin = worker.index('        execute("build", command)')
        end = worker.index('        execute("trial", ["./check"])', begin)
        data[gfn_t4.DRIVER] = worker[:begin]+"""        from gfn_family_column_repeat import build_both
        build_both(execute, report, command)
"""+worker[end:]
        return data


def unpack(report, label):
    assert report[label+"_elf_exit"] == report[label+"_sass_exit"] == 0
    blob = lzma.decompress(base64.b64decode(report[label+"_image"], validate=True))
    asm, cubin = blob.split(b"\0", 1)
    return asm.decode(), cubin


def native_evidence(report, data, original):
    from gfn_family_column import TABLE, MAPPED_TABLE
    from gfn_family_column_audit import audit, constants
    from struct import pack
    import re

    def dispatch_image(name):
        rows = re.findall(r"\{([\d, ]+)\}", data[name])
        assert len(rows) == 40
        image = bytearray()
        for row in rows:
            values = list(map(int, row.split(",")))
            assert len(values) in (142, 143, 152)
            image.extend(pack("<152I", *values, *([0]*(152-len(values)))))
        return bytes(image)

    base, mapped = dispatch_image(TABLE), dispatch_image(MAPPED_TABLE)
    assert report["reference_build_exit"] == 0 and "V13.0.88" in report["version"]
    for label, build in (("reference","reference_build"), ("repeat","build")):
        listing, cubin = unpack(report,label)
        regs = pilot.resources(report[build+"_stderr"])
        profiles = pilot.native(listing)
        fixed = label=="repeat"
        layout = base+mapped if fixed else mapped+base
        assert len(layout)==2*LENGTH
        contents = constants(cubin, profiles, dispatch=layout)
        print(label, "cubin", sha256(cubin).hexdigest(), "registers",regs, "cmem[2]",contents)
        if not fixed:
            assert profiles==original["pipelines"] and regs==original["registers"]
        evidence = audit(listing)
        for k, p in sorted(profiles.items()):
            assert all(p["barriers"][f"BAR.SYNC 0x{n}, 0x200"]==2 for n in (1,2))
            assert p["ops"]["STG.E.U8.SYS"]==1
            expected = 20 if k[0]=="S" and not fixed else 4
            assert p["ops"]["LDG.E.U8.SYS"]==expected
            if k[0]==("K" if fixed else "D"):
                assert p["digest"]==pilot.ARCHIVED["K"+k[1]] and contents[k]=="0000008000000000"
            print(k, p["digest"][:16], evidence["references"][k])
        for multiplier, diff in evidence["diff"].items():
            print("K vs D", multiplier, len(diff["changes"]), diff["counts"], diff["changes"][:3])
        for k, flow in evidence["staged"].items():
            prefix = flow["prologue"]
            paths = sorted(len(path["bytes"]) for path in flow["paths"])
            print(k, "pre-barrier",prefix["memory"],"byte-site path counts",paths,
                  "after",flow["after"]["bytes"])
            assert len(prefix["bytes"])==(0 if fixed else 16)
            assert len(flow["after"]["bytes"])==4
            assert paths and paths[-1]==(0 if fixed else 16)
            assert profiles[k]["ops"]["LDS.U.128"] >= 40


def verify(attempt):
    from mersenne_guarded_replay import RACE
    from gfn_discovery_parity_receipt import check_header

    supervisor = gfn_t4.supervisor(Trial)
    root = supervisor.latest(RACE/("cuda-"+Trial.name),attempt)
    budget = json.loads((root/"budget.json").read_bytes())
    entry, = budget["history"]
    assert entry["zero_balance"] and budget["metered"]==0
    reference = RACE/("cuda-"+pilot.Trial.name)/pilot.INITIAL_ATTEMPT/"report.json"
    raw = reference.read_bytes()
    assert sha256(raw).hexdigest()==pilot.INITIAL_REPORT
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(root,supervisor)
        data = Trial.payload()
        assert report["source"]=={k:sha256(v.encode()).hexdigest() for k,v in data.items()}
        head = check_header(data["parity_schedule.h"])
    print("Released",root.name,entry["report_sha256"])
    print("Build, reference build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"],report["reference_build_seconds"],report["trial_seconds"],
          entry["released"]-entry["started"],len(entry["meter_checks"]),
          budget["elapsed_estimate"],budget["metered"])
    native_evidence(report, data, json.loads(raw))
    rows,sensors = pilot.parse(report,head,orders=ORDERS,initial=INITIAL)
    print("Clock MHz and temperature",sensors)
    print("Timing gate",pilot.compare(rows))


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
    pilot.preflight(data,Trial,typed=True)
    if args.run:
        from gfn_inverse_t4 import run_free
        gfn_t4.require(digest==args.run,"column repeat sources changed")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        return verify(report["attempt"])


if __name__ == "__main__":
    main()
