"""Compare archived B (A), its scaled carry (B) and rotated storage (R) on one composite."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import re
from struct import unpack_from
import sys

import gfn_t4


DRIVER = Path(__file__).name
UNIT = "gfn_discovery_match_trial.cu"
LINK = "gfn_family_column_link.cu"
HEADER = "gfn_family_column_link.cuh"
PREPARE = "gfn_discovery_match_prepare.cuh"
ORDER = ("ARB","BRA","ABR","RBA","BRA","ARB","RAB","BAR")
DISPATCH_DIGEST = "d70b552c6809c58a7bc80e721e5e5d4437418bba65be7aca340af57e3c1c2e39"
# Both audited builds agree on the two middles and eight exterior functions.
# The archived pipeline is the earlier unrotated instantiation with a new name.
EXPECTED = {
    "_ZN11direct_exit5carryILi1ELb0EEEvPKjPKtPjPKhPh":
        "d2e432c40dfefb6c0ad899e159375e7cf7c0328b7c683e442578bd629e68b5de",
    "_ZN11direct_exit5carryILi1ELb1EEEvPKjPKtPjPKhPh":
        "1ddafcfb3ab79e542125df64437386a5ec95ad2cfb9aaf1332bfeaf036c79cbf",
    "_ZN11direct_exit5carryILi3ELb0EEEvPKjPKtPjPKhPh":
        "0444d9d8042a01441125226da65b6570779317c221c62d21ad5ba41cb773fc88",
    "_ZN11direct_exit5carryILi3ELb1EEEvPKjPKtPjPKhPh":
        "bdcf783053adb5ceabe54811837cb32ba1a912f3d14e3170fbdb6dacc9cb3168",
    "_ZN15reuse_transform6detail4bothEPjPKN16folded_transform4BankE":
        "1228fda584c2faa538ebe43cae818e9e212ee3dba8caf509f985a45f7916cb21",
    "_ZN15reuse_transform6detail7rotatedEPjPKN16folded_transform4BankE":
        "79a58248227a0d2a70e76a9ba5f37a17f48258243f51bd8223af75ffd65c516a",
    "_ZN16folded_transform6detail7columnsILb0ELb0EEEvPjPKjPKNS_4BankE":
        "fed2211b4274101bf432a489620b8a8f8a087236d3292d55997f744a2d63ce17",
    "_ZN16folded_transform6detail7columnsILb0ELb1EEEvPjPKjPKNS_4BankE":
        "56cce9f9d504110a1951283bcd81cff4a5acf2c608b9bf35a6defba0ac178fce",
    "_ZN16folded_transform6detail7columnsILb1ELb0EEEvPjPKjPKNS_4BankE":
        "54aab221cfa576782a01cd4fa8dae00baddb0e8ea4afdbc608a6b085829c6769",
    "_ZN16folded_transform6detail7columnsILb1ELb1EEEvPjPKjPKNS_4BankE":
        "71fceac7e469de050e0d1b53964a7f01e0701cee1edc2b75dca27c51ce76543f",
    "_ZN8resident8archivedILi1EEEvPjPKN16folded_transform4BankEPKtPKhPh":
        "817411b7ed3611effdf876c6297dda88fc54a55eda87833ea3200d4ad7fd575b",
    "_ZN8resident8archivedILi3EEEvPjPKN16folded_transform4BankEPKtPKhPh":
        "a19a04dabbfb9d00ce321bcd4d0cbec0b57b3abee3e68af1f18872219dd612a2",
    "_ZN8resident8pipelineILi1ELb0EEEvPjPKN16folded_transform4BankEPKtPKhPh":
        "dab08792fce493e7690fc95eda729135348b9ccf17f70feb7e001ed0a856b88b",
    "_ZN8resident8pipelineILi1ELb1EEEvPjPKN16folded_transform4BankEPKtPKhPh":
        "d66144c468efacc768e4161545c66c9838419142acd9009fc3d708b640084b91",
    "_ZN8resident8pipelineILi3ELb0EEEvPjPKN16folded_transform4BankEPKtPKhPh":
        "ec685fc9b7d0a8853430a782cea1f8fb02da61135927906f3336cb9a01f27591",
    "_ZN8resident8pipelineILi3ELb1EEEvPjPKN16folded_transform4BankEPKtPKhPh":
        "9918df980ed5f54aa33b4ea3ab3a0d3920410c718e8004d86573971e5f97dfef",
}


def sections(data):
    """Bind every timed text and constant section to its ELF module."""
    off, = unpack_from("<Q", data, 40)
    size, n, strings = unpack_from("<HHH", data, 58)
    gfn_t4.require(data[:7]==b"\x7fELF\2\1\1" and size==64 and 0<strings<n, "unexpected ELF")
    entries = [unpack_from("<IIQQQQIIQQ", data, off+i*size) for i in range(n)]

    def segment(index):
        start, length = entries[index][4:6]
        gfn_t4.require(start+length <= len(data), "truncated section")
        return data[start:start+length]

    names = segment(strings)
    labels = [names[e[0]:names.index(b"\0",e[0])].decode() for e in entries]
    for i, name in enumerate(labels):
        if name.startswith(".nv.constant2.") and name[14:] in EXPECTED:
            owner = ".text."+name[14:]
            gfn_t4.require(labels.count(owner)==1 and entries[i][7]==labels.index(owner),
                           "constant owner mismatch")
    return {labels[i]: segment(i) for i,e in enumerate(entries) if e[1]!=8}


def inspect_images(images):
    checks = {}
    dispatch = []
    for image in images:
        elf = sections(image)
        words = elf.get(".nv.constant3", b"")
        if any(name.startswith(".text._ZN8resident8") for name in elf):
            dispatch.append(sha256(words).hexdigest())
        for name in EXPECTED:
            if ".text."+name not in elf:
                continue
            gfn_t4.require(name not in checks, "duplicate timed kernel")
            checks[name] = sha256(elf[".text."+name]).hexdigest()
            if "8resident" in name:
                bias = 568 if "ELb1EEE" in name else 24888
                constant = bias.to_bytes(8,"little")+bytes.fromhex("0000008000000000")
            elif "reuse_transform" in name:
                constant = bytes.fromhex("0000008000000000ffffff7f00000000")
            elif "columns" in name:
                constant = bytes.fromhex("0000008000000000")
            else:
                constant = b""
            gfn_t4.require(elf.get(".nv.constant2."+name,b"")==constant, "wrong constants for "+name)
    gfn_t4.require(dispatch == [DISPATCH_DIGEST], "wrong dispatch image")
    gfn_t4.require(checks==EXPECTED, "unexpected kernels "+str([k for k,v in EXPECTED.items() if checks.get(k)!=v]))
    return checks, dispatch[0]


def registers(build):
    for name in EXPECTED:
        if "8resident" in name:
            regs, shared = 60, 0
        elif "reuse_transform" in name:
            regs, shared = 80, 17408
        elif "columns" in name:
            regs, shared = 64, 32768
        else:
            regs, shared = 43, 7168
        pattern = (rf"Function properties for {name}\n"
                   r"\s*0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
                   rf"[^\n]*Used {regs} registers\b([^\n]*)")
        details, = re.findall(pattern, build)
        gfn_t4.require((re.findall(r"(\d+) bytes smem",details) or ["0"])==[str(shared)],
                       "unexpected static shared memory")
    return {arm:[60,60] for arm in "ABR"}


def inspect_device(report, execute):
    gfn_t4.require("V13.0.88" in report["version"], "unknown CUDA compiler")
    execute("elf", ["cuobjdump","--extract-elf","all","check"])
    images = (p.read_bytes() for p in gfn_t4.DIR.glob("*.cubin"))
    report["kernels"],report["dispatch"] = inspect_images(images)
    registers(report["build_stderr"])


def assemble(orders, seed):
    """Retain the measured B pipeline in the same module as both challengers."""
    from gfn_discovery_match_t4 import manifest
    from gfn_family_ordinal_link import sources, DISPATCH, RING
    from gfn_five_sources import _replace

    data = sources()
    old = sources(scaled=False)
    assert manifest(data)=="2ca4d1ba55c6316e0fe76381d2bcc6503b14603ebafd503fea72885bd939520c"
    assert manifest(old)=="9d48f1b407e04f8067360719732e27065867b782a1cebab4dd43f126f7cc6f99"
    assert {k for k in data if data[k]!=old[k]}=={DISPATCH,RING}
    begin = old[RING].index("template<int A>\nRING_STEP void advance(")
    end = old[RING].index("\n}",begin)+2
    original = _replace(old[RING][begin:end],"void advance(", "void old_advance(")
    data[RING] = data[RING][:begin]+original+"\n\n"+data[RING][begin:]
    begin = old[DISPATCH].index("template<int A, bool Rotated>\n__global__")
    end = old[DISPATCH].index("\n}",begin)+2
    control = old[DISPATCH][begin:end].replace("template<int A, bool Rotated>", "template<int A>")
    control = _replace(control,"pipeline(","archived(").replace("Rotated ? 0 : 1","1")
    control = _replace(control, "Rotated ? int((word>>4)&127u) : t", "t")
    control = _replace(control, "advance<A>", "old_advance<A>")
    assert "Rotated" not in control
    data[DISPATCH] = data[DISPATCH][:begin]+control+"\n\n"+data[DISPATCH][begin:]
    for factor in (1,3):
        declaration = f"Kernel s{factor}();"
        data[HEADER] = _replace(data[HEADER], declaration, declaration+f"\nKernel a{factor}();")
        handle = f"Kernel s{factor}()"
        data[LINK] = _replace(data[LINK],handle,
                              f"Kernel a{factor}() {{ return resident::archived<{factor}>; }}\n"+handle)

    segment = data["gfn_both_segment.cuh"]
    assert segment.count("column_entry::s")==4
    data["gfn_archive_segment.cuh"] = segment.replace("both_segment","archive_segment").replace(
        "column_entry::s","column_entry::a")
    del data["gfn_grouped_segment.cuh"]
    text = data[UNIT].replace("grouped_segment","archive_segment").replace("'G'", "'A'")
    start = text.index("constexpr char order")
    end = text.index("constexpr int threes", start)
    text = text[:start]+"constexpr char order[groups][4] = {"+",".join(map(json.dumps,orders))+"};\n"+text[end:]
    start = text.index("    auto* k = initialize(")
    end = text.index("    // Setup for each arm", start)
    setups = []
    for dest, arm, stem, suffix in (("k","A","archive","a"), ("m","B","both","s"), ("e","R","rotated","r")):
        setups.append(f"""    auto* {dest} = initialize('{arm}',{stem}_segment::resources,folded_transform::roots,
                         column_entry::{suffix}1(),column_entry::{suffix}3(),control);
""")
        assert f"case '{arm}':\n                    run(r,slot,{stem}_segment::Buffers" in text
    data[UNIT] = text[:start]+"".join(setups)+text[end:]
    data[PREPARE] = _replace(data[PREPARE], "20261223047ULL", f"{seed}ULL")
    return data


def configuration(reverse):
    orders = tuple(x[::-1] for x in ORDER) if reverse else ORDER
    seed = 20261223161 if reverse else 20261223137

    class Trial(gfn_t4.Trial):
        name = "gfn-family-ordinal"+("-reverse" if reverse else "")
        driver = DRIVER
        identity = dict(calibration=name, multiplier=484, order=list(orders), seed=seed,
                        steps=6364, scored_steps=28512, reference_end=3196)
        success = "PASS ORDINAL COMPARISON"
        window = 570

        @staticmethod
        def build(compiler,local_gmp):
            cmd = gfn_t4.build(compiler,local_gmp)
            cmd.remove(f"-DQUARTET_ODD={gfn_t4.ODD}")
            start = cmd.index("gfn_product.cu")
            cmd[start:start+2] = ["-I.","-Xptxas=-v",UNIT,LINK,"-ldl"]
            return cmd

        @staticmethod
        def payload():
            from gfn_five_sources import _replace

            data = assemble(orders,seed)
            data[DRIVER] = Path(__file__).read_text()
            data["ordinal_case.py"] = f"REVERSE = {reverse!r}\n"
            worker = Path(gfn_t4.__file__).read_text()
            anchor = '        execute("trial", ["./check"])'
            worker = _replace(worker, anchor,
                              "        from gfn_family_ordinal_t4 import inspect_device\n"
                              "        inspect_device(report, execute)\n"+anchor)
            data[gfn_t4.DRIVER] = _replace(worker,"task.stderr[-16000:]","task.stderr[-64000:]")
            assert sorted(data.keys() | {"ordinal_files.py"}) == list(Trial.files)
            data["ordinal_files.py"] = f"FILES = {Trial.files!r}\n"
            return data

    if (gfn_t4.DIR/"ordinal_files.py").exists():
        from ordinal_files import FILES
        Trial.files = FILES
    else:
        Trial.files = tuple(sorted([*assemble(orders,seed),DRIVER,gfn_t4.DRIVER,"ordinal_case.py","ordinal_files.py"]))
    return Trial


def main():
    if "--remote" in sys.argv:
        from ordinal_case import REVERSE
        return gfn_t4.main(configuration(REVERSE),__doc__)
    if not __debug__:
        raise RuntimeError("enable all checks")
    from gfn_discovery_match_t4 import manifest
    from gfn_family_column_forty_connected import reference
    import gfn_family_ordinal_score as scoring

    cli = ArgumentParser(description=__doc__,allow_abbrev=False)
    cli.add_argument("--reverse",action="store_true")
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--run",metavar="MANIFEST")
    mode.add_argument("--verify",metavar="ATTEMPT")
    args = cli.parse_args()
    trial = configuration(args.reverse)
    original = reference()
    attempt = args.verify
    if not attempt:
        data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
        expected = manifest(data)
        print("Manifest",expected)
        scoring.preflight(trial,data,original)
        if not args.run:
            return
        from gfn_inverse_t4 import run_free
        gfn_t4.require(args.run==expected,"unreviewed payload")
        result = run_free(trial)
        attempt = result["attempt"]
    scoring.verify(trial,attempt,original)


if __name__=="__main__":
    main()
