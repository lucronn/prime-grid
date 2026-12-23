"""Build only the seven signed middle kernels using the pinned offline toolkit."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from resource import RUSAGE_CHILDREN, getrusage
from subprocess import run
from time import monotonic


def compile_mini(folder, toolkit):
    nvcc, dump, disasm = (toolkit/"bin"/name for name in ("nvcc", "cuobjdump", "nvdisasm"))
    for tool, version in [(nvcc, "V13.0.88"), (dump, "V13.0.85"), (disasm, "V13.0.85")]:
        assert version in run([tool, "--version"], check=True, text=True, capture_output=True).stdout
    assert run(["g++-13", "-dumpfullversion"], check=True, capture_output=True).stdout.strip() == b"13.3.0"
    assert not list(folder.glob("*.cubin"))
    image = "mini.cubin"
    start = monotonic()
    with (folder/"compiler.txt").open("w") as log:
        run([nvcc, "-ccbin", "g++-13", "-std=c++17", "-O3", "-arch=sm_75", "-Xptxas=-v",
             "-I.", "--cubin", "mini.cu", "-o", image], cwd=folder, stderr=log, check=True, timeout=60)
    for tool, option, name in [(dump, "--dump-sass", "assembly"), (dump, "--dump-resource-usage", "resource"),
                               (disasm, "--print-code", "second")]:
        with (folder/(name+".txt")).open("w") as out:
            run([tool, option, image], cwd=folder, stdout=out, check=True, timeout=20)
    usage = getrusage(RUSAGE_CHILDREN)
    print("SHA256", sha256((folder/image).read_bytes()).hexdigest())
    print("Child CPU seconds, elapsed, peak KiB", usage.ru_utime+usage.ru_stime, monotonic()-start, usage.ru_maxrss)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all compiler checks")
    parser = ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("toolkit", type=Path)
    args = parser.parse_args()
    compile_mini(args.folder.resolve(), args.toolkit.resolve())
