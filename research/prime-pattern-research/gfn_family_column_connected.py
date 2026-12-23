"""Compare staged roots against archived K over four connected d=484 intervals."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

import gfn_discovery_joint_t4 as joint
from gfn_discovery_joint_t4 import parent, skipped
import gfn_t4


DRIVER = Path(__file__).name
ENTRY = "gfn_family_column_link.cu"
HEADERS = ("gfn_family_column_link.cuh", "gfn_family_column_digest.cuh",
           "gfn_discovery_match_warm.h", "gfn_discovery_parity_restart.h")
SEGMENT = "gfn_resident_segment.cuh"
MAPPED = "gfn_family_column.inc"
PARENT = joint.configuration(484)
ORDERS = ("KR", "RK", "KR", "RK", "RK", "KR", "KR", "RK")
# R in the two-arm checkpoint harness is S in the short K/D/S experiment.
EXPECTED = {
    "K1": "d932b8fda8594a3da19891f84428d2691e88e26203fda4e6786c957f16908b21",
    "K3": "296d402c369d0543c5b995f7af6b5d56447b6ded4a08b7c2f30f9c0ef0e8716e",
    "S1": "817411b7ed3611effdf876c6297dda88fc54a55eda87833ea3200d4ad7fd575b",
    "S3": "a19a04dabbfb9d00ce321bcd4d0cbec0b57b3abee3e68af1f18872219dd612a2",
}


def columns(data):
    """Link four launch handles. No reference or checkpoint constants in this module."""
    from gfn_discovery_match_t4 import isolate
    from gfn_family_column import combined, HEADER, TABLE, rounded, sources_for
    from gfn_family_column_repeat import fixed_dispatch, typed_copy
    from gfn_five_sources import _replace

    def folded(body):
        return skipped.isolate(isolate(body))

    layout = skipped.KERNELS[skipped.TRANSFORM]
    dispatch = "gfn_skipped_dispatch.cuh"
    base = sources_for("K")
    assert folded(base[rounded.LAYOUT]) == data[layout]
    assert folded(base[HEADER]) == data[dispatch]
    assert base[TABLE] == data[TABLE]
    new = combined()
    data[MAPPED] = new[MAPPED]
    text = folded(typed_copy(new[rounded.LAYOUT]))
    # Exclude the exterior columns and middle entry points from the second module.
    for marker in ("template<int From, int To>\nPAIR_INLINE void reorder", "inline void square("):
        before = "#if defined(__CUDACC__) || defined(__CUDA__)\n"+marker
        text = _replace(text,before,"#if !defined(COLUMN_KERNELS)\n"+marker)
    data[layout] = text

    text = folded(fixed_dispatch(new[HEADER]))
    k, rest = text.split("namespace folded_ring::remapped {")
    s = rest.split("namespace folded_ring::resident {")[1]
    data[dispatch] = k+"namespace resident {\nusing namespace folded_ring;\n"+s
    constants = k[k.index("namespace folded_ring {"):k.index("#if defined(__CUDACC__)")]
    data["gfn_skipped_ring_kernel.cuh"] = (
        '#pragma once\n#include "gfn_family_column_link.cuh"\n'+constants+"}\n")
    common = data["gfn_skipped_segment.cuh"]
    assert common.count("folded_ring::pipeline<") == 4
    for name, stem, arm in (("gfn_skipped_segment.cuh","folded","k"),(SEGMENT,"resident","s")):
        text = common.replace("folded_segment",stem+"_segment")
        for a in ("1","3"):
            text = text.replace(f"folded_ring::pipeline<{a}>", f"column_entry::{arm}{a}()")
        data[name] = text


def comparison(text):
    from gfn_discovery_resident_t4 import comparison as two_arm, Trial as old
    from gfn_five_sources import _replace

    text = two_arm(text)
    text = _replace(text, "arm=='K' ? folded_ring::block_threads : resident::rows",
                    "folded_ring::block_threads")
    for stem, arm in (("folded_ring","k"), ("resident","s")):
        for a in ("1","3"):
            text = _replace(text, f"{stem}::pipeline<{a}>", f"column_entry::{arm}{a}()")
    text = _replace(text, "    comparison.verify(reference);", """    comparison.verify(reference);
    column_cache::record(warm,start[0],start_bits[0]);
    for (int i=0; i<intervals; ++i) {
        const auto& pair = comparison.live[2*i];
        column_cache::record(warm+(i+1)*mixed,pair.image,pair.bits);
    }""")
    return '#include "gfn_family_column_digest.cuh"\n'+_replace(text,old.success,Trial.success)


def inspect_module(report, execute):
    """Require the same instruction bytes as the short repeat, including all scheduling bits."""
    from struct import unpack_from

    execute("elf", ["cuobjdump","--extract-elf","all","check"])
    images = [p.read_bytes() for p in gfn_t4.DIR.glob("*.cubin")]
    module, = [b for b in images if b".text._ZN8resident8pipeline" in b]
    gfn_t4.require(module[:7]==b"\x7fELF\x02\x01\x01", "expected 64-bit CUDA module")
    offset, = unpack_from("<Q",module,40)
    size, count, names = unpack_from("<HHH",module,58)
    gfn_t4.require(size==64 and 0<names<count, "invalid section layout")
    entries = [unpack_from("<IIQQQQIIQQ",module,offset+i*size) for i in range(count)]
    def body(index):
        start, length = entries[index][4:6]
        gfn_t4.require(start+length <= len(module) and length, "truncated section")
        return module[start:start+length]
    strings = body(names)
    labels = [strings[e[0]:strings.index(b"\0",e[0])].decode() for e in entries]
    gfn_t4.require(labels.count(".nv.constant3")==1, "missing dispatch")
    dispatch = body(labels.index(".nv.constant3"))
    hashes = [sha256(dispatch[i:i+24320]).hexdigest() for i in (0,24320)]
    gfn_t4.require(len(dispatch)==48640 and hashes==[
        "f482ed80f45dc28a4e4e2e6bb91df15533256f639ef1db8fd3bf810246c91342",
        "add347b9ffb9317adbeddcc07f7905ef01284a13689814da9d65f10819e6a197"], "wrong dispatch bytes")
    kernels = {}
    for key in EXPECTED:
        stem = "11folded_ring" if key[0]=="K" else "8resident"
        name = f"_ZN{stem}8pipelineILi{key[1]}EEEvPjPKN16folded_transform4BankEPKtPKhPh"
        index = labels.index(".text."+name)
        constant = labels.index(".nv.constant2."+name)
        gfn_t4.require(entries[constant][7]==index,"constant owner")
        contents = "0000008000000000" if key[0]=="K" else "38610000000000000000008000000000"
        gfn_t4.require(body(constant).hex()==contents,"constant bytes")
        kernels[key] = sha256(body(index)).hexdigest()
    report.update(kernels=kernels,dispatch=hashes,module=sha256(module).hexdigest())
    gfn_t4.require(kernels==EXPECTED, "device instruction drift")


class Trial(PARENT):
    name = "gfn-family-column-connected"
    identity = dict(calibration=name,multiplier=484,steps=6364,scored_steps=19008,
                    order=list(ORDERS),method="typed")
    driver = DRIVER
    files = (*PARENT.files,DRIVER,ENTRY,*HEADERS,SEGMENT,MAPPED)
    window = 660
    success = "PASS COLUMN CONNECTED"

    @staticmethod
    def build(compiler,local_gmp):
        command = PARENT.build(compiler,local_gmp)
        command.insert(command.index(parent.UNIT)+1,ENTRY)
        return command

    @staticmethod
    def payload():
        from gfn_discovery_match_t4 import manifest
        from gfn_discovery_resident_t4 import SIGNED_MANIFEST
        from gfn_discovery_signed_middle_t4 import Trial as Signed
        from gfn_five_sources import _replace

        original = Signed.payload()
        gfn_t4.require(manifest(original)==SIGNED_MANIFEST,"signed parent drift")
        data = {name:original[name] for name in PARENT.files}
        columns(data)
        data[parent.UNIT] = comparison(data[parent.UNIT])
        for name in (DRIVER,ENTRY,*HEADERS):
            data[name] = (gfn_t4.DIR/name).read_text()
        anchor = '        execute("trial", ["./check"])'
        data[gfn_t4.DRIVER] = _replace(data[gfn_t4.DRIVER], anchor,
            """        from gfn_family_column_connected import inspect_module
        inspect_module(report,execute)
"""+anchor)
        return data


def preflight(data):
    from subprocess import run
    from tempfile import TemporaryDirectory
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_middle_reference import check_header
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
    from gfn_dither_columns_ptx import kernel_bodies

    check_header(data[parent.HEADER])
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, text in data.items():
            (folder/name).write_text(text)
        worker = f"""from gfn_family_column_connected import Trial
assert Trial.files == {Trial.files!r} and Trial.identity == {Trial.identity!r}
assert Trial.build("g++-13",True)=={Trial.build("g++-13",True)!r}
assert Trial.build("g++",False)=={Trial.build("g++",False)!r}
"""
        run([sys.executable,"-B","-E","-S","-c",worker],cwd=folder,check=True,timeout=15)
        (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST+DECLARATIONS)
        (folder/"cooperative_groups.h").write_text(STUB)
        (folder/"sys").mkdir()
        (folder/"sys/random.h").write_text("#pragma once\n")
        flags = ["-isystem","/opt/homebrew/include"]
        all_kernels = {}
        for unit in (parent.UNIT,ENTRY):
            run([CLANG,"-std=c++17","-I.","-x","cuda","--cuda-gpu-arch=sm_75",
                 "-nocudainc","-nocudalib","-fsyntax-only",*flags,unit],
                cwd=folder,check=True,timeout=40)
            kernels = list(kernel_bodies(folder,f"#include <{unit}>\n",*flags))
            print(unit,"kernels",len(kernels))
            assert len(kernels)==(4 if unit==ENTRY else 23)
            for symbol,body,op in kernels:
                assert symbol not in all_kernels
                all_kernels[symbol] = body,op
        for stem in ("11parity_ring","11folded_ring","8resident"):
            for a in ("1","3"):
                name = f"_ZN{stem}8pipelineILi{a}EEE"
                (body,op), = [pair for key,pair in all_kernels.items() if key.startswith(name)]
                assert op["ld.global.b8"]==4 and op["st.global.b8"]==1
                assert op["ld.const.b32"]==op["bar.sync"]==1+(stem=="8resident")
                assert body.count("barrier.sync 1, 512;")==2 and body.count("barrier.sync 2, 512;")==1
                print(stem,a,"PTX instructions",op.total())


def assess(report):
    from gfn_discovery_resident_receipt import assess as measure, SUCCESS

    assert report["elf_exit"]==0 and report["kernels"]==EXPECTED
    assert report["dispatch"]==["f482ed80f45dc28a4e4e2e6bb91df15533256f639ef1db8fd3bf810246c91342",
                                "add347b9ffb9317adbeddcc07f7905ef01284a13689814da9d65f10819e6a197"]
    lines = report["trial"].splitlines()
    assert lines[-1]==Trial.success
    fingerprints = []
    for step, line in zip((28,1612,3196,4780,6364),lines[-6:-1],strict=True):
        m = re.fullmatch(rf"CANONICAL {step} ([0-9a-f]{{64}}) ([0-9a-f]{{64}})",line)
        assert m
        fingerprints.extend(m.groups())
    assert len(set(fingerprints))==10
    assert fingerprints[:2]==["82ee0295cdffa7fe594af4b84f2568a8e0866b1f317cd454f239d9c049b3adcb",
                              "97bbb48fe00797e31d2410d99eba41d22222766a746f02330086053d6624b480"]
    for key in ("1","3"):
        line = f"KERNEL R {key} 60 65536 1"
        assert lines.count(line)==1 and lines.count(f"KERNEL K {key} 64 65536 1")==1
    print("Canonical halves",fingerprints)
    return measure(dict(report,trial="\n".join(lines[:-6]+[SUCCESS])))["R"]


def verify(attempt):
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_middle_reference import check_header
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name),attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert receipt["zero_balance"] is True and ledger["metered"]==0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder,runner)
        data = Trial.payload()
        assert report["source"]=={k:sha256(v.encode()).hexdigest() for k,v in data.items()}
        check_header(data[parent.HEADER])
    print("Attempt, digest, source manifest",attempt,receipt["report_sha256"],manifest(data))
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"],report["trial_seconds"],receipt["released"]-receipt["started"],
          len(receipt["meter_checks"]),ledger["elapsed_estimate"],ledger["metered"])
    timing,*prices = assess(report)
    if timing:
        from gfn_family_column_price import evaluate
        print("Eligible for independent repeat",evaluate(*prices))
    return timing,prices


def main():
    gfn_t4.require(__debug__,"enable verification checks")
    if "--remote" in sys.argv or sys.argv[1:]==["--status"]:
        return gfn_t4.main(Trial,__doc__)
    cli = ArgumentParser(description=__doc__,allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--run",metavar="MANIFEST")
    mode.add_argument("--verify",metavar="ATTEMPT")
    args = cli.parse_args()
    if args.verify:
        return verify(args.verify)
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_resident_receipt import ORDERS as expected, self_test

    assert expected==ORDERS
    data,_ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest",digest)
    preflight(data)
    self_test()
    if args.run:
        from gfn_inverse_t4 import run_free
        gfn_t4.require(digest==args.run,"connected comparison sources changed")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        return verify(report["attempt"])


if __name__=="__main__":
    main()
