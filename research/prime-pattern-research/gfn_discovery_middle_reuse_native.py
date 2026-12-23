"""Rebuild the exact combined K/N/B worker executable without allocating a GPU."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from resource import RUSAGE_CHILDREN, getrusage
from subprocess import run
import sys
from tempfile import TemporaryDirectory
from time import monotonic


MANIFEST = "761e444e660abb69f8f9b1ee9284acf0c83aadff1b85e9fac8b147bdc74031d6"
MODULE = "62861198f12d7e4a9308e01f06c868de692bcee1f4d49c1d83b197567d3df5ea"


def build(source, toolkit):
    sys.path.insert(0, str(source))
    from gfn_discovery_middle_reuse_t4 import Trial
    from gfn_discovery_middle_reuse_sass import summarize, verify

    start = monotonic()
    folder = source.parent/"compiled"
    folder.mkdir()
    for name in Trial.files:
        (folder/name).write_bytes((source/name).read_bytes())

    def execute(cmd, cwd=folder):
        return run(cmd, cwd=cwd, check=True, capture_output=True, text=True, timeout=120)

    tools = toolkit/"bin"
    command = Trial.build("g++-13", False)
    assert command[0] == "nvcc"
    assert "V13.0.88" in execute([tools/"nvcc", "--version"]).stdout
    assert execute(["g++-13", "-dumpfullversion"]).stdout.strip() == "13.3.0"
    result = execute([tools/"nvcc", *command[1:]])
    (folder/"compiler.txt").write_text(result.stderr)
    dump = tools/"cuobjdump"
    listing = execute([dump, "--dump-sass", "check"]).stdout
    (folder/"assembly.txt").write_text(listing)
    print("Combined executable compiler drift", verify(summarize(listing)))
    with TemporaryDirectory(dir=folder) as tmp:
        execute([dump, "--extract-elf", "all", folder/"check"], tmp)
        images = {image: execute([dump, "--dump-resource-usage", image]).stdout
                  for image in Path(tmp).glob("*.cubin")}
        assert sum(report.count("Function ") for report in images.values()) == 27
        cubin, = [image for image, report in images.items() if report.count("Function ") == 27]
        (folder/"resource.txt").write_text(images[cubin])
        cubin.replace(folder/"square.cubin")
    second = execute([tools/"nvdisasm", "--print-code", "square.cubin"]).stdout
    (folder/"second.txt").write_text(second)
    usage = getrusage(RUSAGE_CHILDREN)
    print("Build CPU seconds, wall seconds, peak KiB", usage.ru_utime+usage.ru_stime,
          monotonic()-start, usage.ru_maxrss)


def verify_module(folder):
    """Check the linked image, including constant tables outside the instruction listing."""
    image = (folder/"square.cubin").read_bytes()
    if not image or (folder/"check").read_bytes().count(image) != 1:
        raise ValueError("Expected one copy of the audited CUDA module in check")
    # nvcc repeats one build-specific identifier across the private symbols.
    symbol = re.compile(rb"(_ZN61_GLOBAL__N__|_ZN59_INTERNAL_)([0-9a-f]{8})(?=_28_gfn_discovery_match_trial_cu_)")
    tags = symbol.findall(image)
    if len(tags) != 16 or len({tag for _, tag in tags}) != 1:
        raise ValueError("Unexpected private symbols in the CUDA module")
    canonical = symbol.sub(lambda match: match[1]+b"00000000", image)
    if sha256(canonical).hexdigest() != MODULE:
        raise ValueError("Combined CUDA module differs from the audited build")
    return sha256(image).hexdigest()


def audit(folder):
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_middle_native import profile
    from gfn_discovery_middle_reuse import requests
    from gfn_discovery_middle_reuse_receipt import registers
    from gfn_discovery_middle_reuse_sass import summarize, verify, SYMBOLS
    from gfn_discovery_middle_reuse_t4 import Trial
    from gfn_skip_counts import instructions
    from gfn_skip_root_stalls import controls

    data = Trial.payload()
    assert manifest(data) == MANIFEST
    assert all((folder/key).read_bytes() == value.encode() for key, value in data.items())
    print("Source files and manifest", len(data), MANIFEST)
    print("Linked module SHA-256", verify_module(folder))
    assembly = (folder/"assembly.txt").read_text()
    listing = instructions(assembly, False, kernel_count=27)
    assert listing == instructions((folder/"second.txt").read_text(), True, kernel_count=27)
    timing = controls(folder, listing)
    resources = (folder/"resource.txt").read_text()
    log = (folder/"compiler.txt").read_text()
    print("Cooperative pipeline registers", registers(log))
    summary = summarize(assembly)
    variants = {"K": "skipped", "N": "shared_negate", "B": "shared_both"}
    for arm, symbol in SYMBOLS.items():
        match = re.search(rf"Function {symbol}:\s+REG:(\d+) STACK:0 SHARED:17408 LOCAL:0", resources)
        count = int(match[1])
        entry, = [s for s in log.split("Compiling entry function '") if s.startswith(symbol+"'")]
        assert 0 < count <= 80 and f"Used {count} registers" in entry
        code = listing[symbol]
        visits, spacing, waits, _ = profile(code, timing[symbol])
        sectors, byte_count = requests(code[:visits], variants[arm])
        expected = summary[arm]
        assert (visits, spacing, waits) == (expected["visits"], expected["spacing"], expected["waits"])
        assert sectors == 8*expected["root_sectors"] and byte_count == 256*expected["root_bytes"]
        print(arm, "registers", count, expected)
    differences = verify(summary)
    print("Combined vs each individual kernel", differences)
    assert not differences


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the combined image checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("build", "audit"))
    cli.add_argument("folder", type=Path)
    cli.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = cli.parse_args()
    if args.action == "build":
        build(args.folder.resolve(), args.toolkit.resolve())
    else:
        audit(args.folder.resolve())
