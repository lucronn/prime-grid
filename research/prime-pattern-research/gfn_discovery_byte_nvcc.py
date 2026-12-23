"""Build complete staged prime-test executables with the real cooperative runtime."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from resource import RUSAGE_CHILDREN, getrusage
from subprocess import run
from time import monotonic


UNIT = "gfn_discovery_match_trial.cu"
LINK = "gfn_family_column_link.cu"


def payload(arm):
    from gfn_discovery_byte_resident import sources
    from gfn_discovery_match_t4 import manifest
    from gfn_family_column_middle import sources as scalar
    from gfn_family_column_middle_t4 import SOURCE

    if arm == "S":
        data = scalar()
        assert manifest(data) == SOURCE
    elif arm == "combined":
        from gfn_discovery_byte_compare import sources as together
        data = together()
    else:
        assert arm in ("M", "F")
        data = sources(four=arm == "F")
    assert {name for name in data if name.endswith(".cu")} == {UNIT, LINK}
    assert not {"cuda_runtime.h", "cooperative_groups.h"}.intersection(data)
    return data


def stage(folder, arm, *, write):
    data = payload(arm)
    if write:
        folder.mkdir(parents=True)
    digest = sha256()
    for name, body in sorted(data.items()):
        file = folder/name
        if write:
            file.write_text(body)
        assert file.read_bytes() == body.encode(), file
        digest.update(name.encode()+b"\0"+sha256(body.encode()).digest())
    print(arm, len(data), "files", digest.hexdigest(), flush=True)


def build(folder, toolkit):
    nvcc, dump, disasm = (toolkit/"bin"/name for name in ("nvcc", "cuobjdump", "nvdisasm"))
    for tool, version in [(nvcc, "V13.0.88"), (dump, "V13.0.85"), (disasm, "V13.0.85")]:
        assert version in run([tool, "--version"], check=True, text=True, capture_output=True).stdout
    assert run(["g++-13", "-dumpfullversion"], check=True, capture_output=True).stdout.strip() == b"13.3.0"
    assert not list(folder.glob("*.cubin"))
    assert not (folder/"cooperative_groups.h").exists() and not (folder/"cuda_runtime.h").exists()
    cmd = [nvcc, "-ccbin", "g++-13", "-std=c++17", "-O3", "-arch=sm_75", "-Xcompiler=-pthread",
           "-o", "check", "-I.", "-Xptxas=-v", UNIT, LINK, "-ldl", "-lgmpxx", "-lgmp"]
    start = monotonic()
    result = run(cmd, cwd=folder, text=True, capture_output=True, timeout=120)
    (folder/"compiler.txt").write_text(result.stdout + result.stderr)
    if result.returncode:
        raise RuntimeError(result.stderr[-2400:])
    for name, flag in (("assembly", "--dump-sass"), ("resource", "--dump-resource-usage")):
        with (folder/(name+".txt")).open("w") as out:
            run([dump, flag, "check"], cwd=folder, stdout=out, check=True, timeout=20)
    run([dump, "--extract-elf", "all", "check"], cwd=folder, check=True, capture_output=True, timeout=20)
    images = sorted(folder.glob("*.cubin"))
    assert len(images) == 3
    with (folder/"second.txt").open("w") as out:
        for image in images:
            contents = image.read_bytes()
            print(folder.name, image.name, sha256(contents).hexdigest(), flush=True)
            if b".text._ZN8resident8pipeline" in contents or b".text._ZN15reuse_transform" in contents:
                run([disasm, "--print-code", image.name], cwd=folder, stdout=out, check=True, timeout=20)
    usage = getrusage(RUSAGE_CHILDREN)
    print("Cumulative child CPU seconds, wall this build, peak KiB",
          usage.ru_utime+usage.ru_stime, monotonic()-start, usage.ru_maxrss, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all preflight checks")
    parser = ArgumentParser()
    parser.add_argument("action", choices=("stage", "build", "verify"))
    parser.add_argument("root", type=Path)
    parser.add_argument("arms", nargs="+", choices=("S", "M", "F", "combined"))
    parser.add_argument("--toolkit", type=Path, default=Path("/tmp/gfn-cuda"))
    args = parser.parse_args()
    for arm in args.arms:
        folder = args.root.resolve()/arm
        if args.action == "build":
            build(folder, args.toolkit.resolve())
        else:
            stage(folder, arm, write=args.action == "stage")
