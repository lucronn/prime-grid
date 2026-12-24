"""Check and time a local handoff against the staged B pipeline on d=484."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import re
from struct import unpack_from
import sys

import gfn_t4
from gfn_t4 import require


DRIVER = Path(__file__).name
UNIT = "gfn_discovery_match_trial.cu"
LINK = "gfn_family_column_link.cu"
PACKED = "63ec6c2bfa8130c1543ed7488963fe015c05bc9bf3ff063f9bde29568afb8746"
SOURCE = "6b1552b79b594416e8154082c62dff31a34dd4748365e1a5fb928305ac53b6a0"
ORDER = ("BKP", "PKB", "BPK", "KPB", "PKB", "BKP", "KBP", "PBK")
EXPECTED = {
    "_ZN15reuse_transform6detail4bothEPjPKN16folded_transform4BankE":
        "1228fda584c2faa538ebe43cae818e9e212ee3dba8caf509f985a45f7916cb21",
    "_ZN16folded_transform6detail7columnsILb1EEEvPjPKjPKNS_4BankE":
        "54aab221cfa576782a01cd4fa8dae00baddb0e8ea4afdbc608a6b085829c6769",
    "_ZN16folded_transform6detail7columnsILb0EEEvPjPKjPKNS_4BankE":
        "fed2211b4274101bf432a489620b8a8f8a087236d3292d55997f744a2d63ce17",
    "_ZN16folded_transform6detail6middleEPjPKNS_4BankE":
        "f875c9d04cd0040a91ffb6cf9e5296d005c98bcf1a64dd872b8f33d0d40450f1",
    "_ZN11direct_exit5carryILi3EEEvPKjPKtPjPKhPh":
        "0444d9d8042a01441125226da65b6570779317c221c62d21ad5ba41cb773fc88",
    "_ZN11direct_exit5carryILi1EEEvPKjPKtPjPKhPh":
        "d2e432c40dfefb6c0ad899e159375e7cf7c0328b7c683e442578bd629e68b5de",
    "_ZN8resident8pipelineILi3EEEvPjPKN16folded_transform4BankEPKtPKhPh":
        "a19a04dabbfb9d00ce321bcd4d0cbec0b57b3abee3e68af1f18872219dd612a2",
    "_ZN8resident8pipelineILi1EEEvPjPKN16folded_transform4BankEPKtPKhPh":
        "817411b7ed3611effdf876c6297dda88fc54a55eda87833ea3200d4ad7fd575b",
    "_ZN8resident4peerILi3EEEvPjPKN16folded_transform4BankEPKtPKhPhS1_":
        "5156f81dc049dc62a058a3571c059c43668f308a0de3d9ea16681cb9320ba0ac",
    "_ZN8resident4peerILi1EEEvPjPKN16folded_transform4BankEPKtPKhPhS1_":
        "024aa2b5d75eaf15fc51f3f4b2e6665208a9d5edc7eb4e3c7197b10d69f9994f",
}


def image_sections(data):
    """Read the timed text and constant sections, checking their ELF owners."""
    off, = unpack_from("<Q", data, 40)
    width, count, names = unpack_from("<HHH", data, 58)
    require(data[:7] == b"\x7fELF\2\1\1" and width == 64 and 0 < names < count, "ELF header")
    headers = [unpack_from("<IIQQQQIIQQ", data, off+i*width) for i in range(count)]

    def content(entry):
        pos, size = entry[4:6]
        require(pos+size <= len(data) and entry[1] != 8, "missing ELF data")
        return data[pos:pos+size]

    table = content(headers[names])
    labels = [table[h[0]:table.index(b"\0", h[0])].decode() for h in headers]
    result = {}
    for label, header in zip(labels, headers, strict=True):
        if label.startswith((".text.", ".nv.constant2.")) or label == ".nv.constant3":
            require(label not in result, "duplicate ELF section")
            if label.startswith(".nv.constant2.") and label[14:] in EXPECTED:
                require(labels[header[7]] == ".text."+label[14:], "constant owner mismatch")
            result[label] = content(header)
    return result


def inspect_images(folder):
    kernels = {}
    dispatch = []
    paths = list(folder.glob("*.cubin"))
    require(len(paths) == 3, "unexpected CUDA module count")
    high = (1 << 31).to_bytes(8, "little")
    for path in paths:
        elf = image_sections(path.read_bytes())
        for name in EXPECTED:
            if ".text."+name not in elf:
                continue
            require(name not in kernels, "duplicate timed function")
            kernels[name] = sha256(elf[".text."+name]).hexdigest()
            if "resident" in name:
                bias = 568 if "4peer" in name else 24888
                expected = bias.to_bytes(8, "little")+high
                dispatch.append(sha256(elf[".nv.constant3"]).hexdigest())
            elif "reuse_transform" in name:
                expected = high+((1 << 31)-1).to_bytes(8, "little")
            elif "folded_transform6detail" in name:
                expected = high
            else:
                expected = b""
            require(elf.get(".nv.constant2."+name, b"") == expected, "constant mismatch "+name)
    require(kernels == EXPECTED and dispatch == [PACKED]*4, "timed code or table mismatch")
    return kernels, PACKED


def registers(build):
    for name in EXPECTED:
        if "resident" in name:
            count, shared = 60, 0
        elif "columns" in name:
            count, shared = 64, 32768
        elif "direct_exit" in name:
            count, shared = 43, 7168
        else:
            count, shared = 80, 17408
        pattern = (rf"Function properties for {name}\n"
                   r"\s*0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
                   rf"[^\n]*Used {count} registers\b([^\n]*)")
        details, = re.findall(pattern, build)
        require((re.findall(r"(\d+) bytes smem", details) or ["0"]) == [str(shared)], "shared bytes")
    return {arm: [60, 60] for arm in "KNB"}


def inspect_device(report, execute):
    require("V13.0.88" in report["version"], "unknown compiler")
    execute("elf", ["cuobjdump", "--extract-elf", "all", "check"])
    report["kernels"], report["dispatch"] = inspect_images(gfn_t4.DIR)
    registers(report["build_stderr"])


def assemble(orders, seed):
    from gfn_discovery_match_t4 import PREPARE, manifest
    from gfn_family_peer_link import sources
    from gfn_five_sources import _replace

    data = sources()
    require(manifest(data) == SOURCE, "offline source drift")
    data[PREPARE] = _replace(data[PREPARE], "20261223047ULL", f"{seed}ULL")
    body = data[UNIT]
    initial = ("PBK", "KBP", "BPK", "KPB", "KBP", "PBK", "PKB", "BKP")
    body = _replace(body, ",".join(map(json.dumps, initial)), ",".join(map(json.dumps, orders)))
    # Initialize the priced B first so both receipt readers see the control first.
    start = body.index("    auto* k = initialize(")
    end = body.index("    // Setup for each arm", start)
    setup = []
    for dest, arm, stem, suffix in (("k", "B", "both", "s"), ("m", "P", "peer", "p"),
                                    ("e", "K", "folded", "s")):
        assert f"case '{arm}':\n                    run(r,slot,{stem}_segment::Buffers" in body
        setup.append(f"""    auto* {dest} = initialize('{arm}',{stem}_segment::resources,folded_transform::roots,
                         column_entry::{suffix}1(),column_entry::{suffix}3(),control);
""")
    data[UNIT] = body[:start]+"".join(setup)+body[end:]
    return data


def configuration(reverse):
    orders = tuple(x[::-1] for x in ORDER) if reverse else ORDER
    seed = 20261224047 if reverse else 20261224021

    class Trial(gfn_t4.Trial):
        name = "gfn-family-peer"+("-reverse" if reverse else "")
        driver = DRIVER
        success = "PASS PEER SQUARE"
        identity = dict(calibration=name, multiplier=484, seed=seed, order=list(orders),
                        steps=6364, scored_steps=28512, reference_end=3196)
        window = 570

        @staticmethod
        def build(compiler, local_gmp):
            cmd = gfn_t4.build(compiler, local_gmp)
            cmd.remove(f"-DQUARTET_ODD={gfn_t4.ODD}")
            start = cmd.index("gfn_product.cu")
            cmd[start:start+2] = ["-I.", "-Xptxas=-v", UNIT, LINK, "-ldl"]
            return cmd

        @staticmethod
        def payload():
            from gfn_five_sources import _replace

            data = assemble(orders, seed)
            data[DRIVER] = Path(__file__).read_text()
            data["peer_case.py"] = f"REVERSE = {reverse!r}\nFILES = {Trial.files!r}\n"
            worker = Path(gfn_t4.__file__).read_text()
            old = '        execute("trial", ["./check"])'
            worker = _replace(worker, old, "        from gfn_family_peer_t4 import inspect_device\n"
                              "        inspect_device(report, execute)\n"+old)
            data[gfn_t4.DRIVER] = _replace(worker, "task.stderr[-16000:]", "task.stderr[-64000:]")
            return data

    if "--remote" in sys.argv:
        from peer_case import FILES
        Trial.files = FILES
    else:
        Trial.files = tuple(sorted([*assemble(orders, seed), DRIVER, gfn_t4.DRIVER, "peer_case.py"]))
    return Trial


def main():
    require(__debug__, "enable trial checks")
    if "--remote" in sys.argv:
        from peer_case import REVERSE
        return gfn_t4.main(configuration(REVERSE), __doc__)

    import gfn_family_peer_score as score
    from gfn_discovery_match_t4 import manifest
    from gfn_family_column_forty_connected import reference

    parser = ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--reverse", action="store_true")
    parser.add_argument("--native", type=Path, help="also check the offline acquire build")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--run", metavar="MANIFEST")
    group.add_argument("--verify", metavar="ATTEMPT")
    args = parser.parse_args()
    trial = configuration(args.reverse)
    original = reference()
    attempt = args.verify
    if not attempt:
        data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
        expected = manifest(data)
        print("Manifest", expected, flush=True)
        score.preflight(trial, data, original, args.native)
        if not args.run:
            return
        from gfn_inverse_t4 import run_free
        require(args.run == expected, "worker changed since preflight")
        trial.payload = staticmethod(lambda: data)
        attempt = run_free(trial)["attempt"]
    score.verify(trial, attempt, original)


if __name__ == "__main__":
    main()
