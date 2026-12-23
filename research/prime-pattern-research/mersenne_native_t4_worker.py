"""One supervised CUDA replay from the exact seed, in a new Colab directory."""

import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
import time
import traceback


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def execute(label, command, cutoff, *, cwd=None, limit=150):
    Path("progress.tmp").write_text(label)
    os.replace("progress.tmp", "progress")
    path = Path("latest.log")
    remaining = cutoff - time.time()
    if remaining < 2:
        raise TimeoutError("Time limit before " + label)
    start = time.monotonic()
    with path.open("wb") as output:
        subprocess.run(command, cwd=cwd, stdout=output, stderr=subprocess.STDOUT,
                       check=True, timeout=min(limit, remaining), stdin=subprocess.DEVNULL)
    return time.monotonic() - start


def share_objects(original, target):
    """Reuse only unchanged translation units from this very same build."""
    def inputs(tree):
        return {file.relative_to(tree): digest(file) for file in (tree / "src").rglob("*")
                if file.is_file() and file.name not in ("bundle.cpp", "main.cpp", "Gpu.cpp")
                and file.suffix != ".cl"}

    if inputs(original) != inputs(target) or digest(original/"Makefile") != digest(target/"Makefile"):
        raise ValueError("Incompatible CUDA object cache")
    changed = shutil.ignore_patterns("prpll", "bundle.o", "main.o", "Gpu.o")
    shutil.copytree(original / "build-cuda", target / "build-cuda", ignore=changed)


def trial(report, settings):
    cutoff = settings["cutoff"] - 20
    if digest("source.tar.gz") != settings["archive"]:
        raise ValueError("Archive digest mismatch")
    report["source"] = settings["archive"]
    report["worker"] = digest(__file__)
    with tarfile.open("source.tar.gz") as archive:
        archive.extractall(filter="data")

    if not Path("/usr/include/gmpxx.h").is_file():
        execute("Installing GMP headers", ["apt-get", "-y", "--no-install-recommends",
                                          "install", "libgmp-dev"], cutoff, limit=35)
    compiler = next(c for c in ("g++-13", "g++-12", "g++-11", "g++") if shutil.which(c))
    report["compiler"] = subprocess.check_output([compiler, "-dumpfullversion"], text=True).strip()
    report["device"] = subprocess.check_output(
        ["nvidia-smi", "--query-gpu=name,compute_cap,driver_version", "--format=csv,noheader"],
        text=True, timeout=8).strip()
    flags = "-O1 -std=c++20 -DNDEBUG -DCUDA_BACKEND -Isrc/cuda -I/usr/local/cuda/include"
    make = ["make", "-s", "-j2", "CUDA=1", "CXX=" + compiler, "CXXFLAGS=" + flags,
            "VERSION=1f58cbc624", "LDFLAGS=-L/usr/local/cuda/lib64/stubs"]
    report["builds"] = {}
    report["trials"] = []
    for visit in settings["visits"]:
        size, mode = visit["size"], visit["mode"]
        tree = Path("guarded" if visit["guard"] else "stock")
        binary = tree / "build-cuda/prpll"
        if not binary.exists():
            if (tree / "revision").read_text().strip() != settings["revision"]:
                raise ValueError("Wrong PRPLL revision")
            if settings["layout"] and report["builds"]:
                share_objects(Path(next(iter(report["builds"]))), tree)
            elapsed = execute("Building " + tree.name, make, cutoff, cwd=tree)
            report["builds"][tree.name] = dict(seconds=elapsed, binary=digest(binary))
        label = f"{visit['name']} {mode} ({len(report['trials'])+1}/{len(settings['visits'])})"
        command = [str(binary), settings["plans"][str(size)], mode]
        if settings["layout"]:
            command.append(str(visit["inplace"]))
        limits = {"geometric": 575, "interleave": 405, "direct": 495, "crossover": 1060, "eleven": 660}
        resident = mode in limits
        limit = limits.get(mode, 85)
        elapsed = execute(label, command, cutoff, limit=limit)
        log = Path("latest.log").read_text(errors="replace")
        if len(log) > (64000 if resident else 12000):
            raise ValueError("Unexpected output length")
        report["trials"].append(dict(**visit, seconds=elapsed, log=log))
        if mode in ("direct", "crossover", "eleven"):
            report["direct_hashes"] = {}
            for name in settings["registers"]:
                path = Path(name)
                if path.stat().st_size != settings["width"]:
                    raise ValueError("Wrong direct register width for " + name)
                report["direct_hashes"][name] = digest(path)
            continue
        if mode == "record" or resident:
            hashes = {}
            for name in settings["expected"]:
                if Path(name).stat().st_size != settings["width"]:
                    raise ValueError("Wrong width for " + name)
                hashes[name] = digest(name)
            report["hashes"] = hashes
            if hashes != settings["expected"]:
                raise ValueError("Independent GMP comparison failed")
        if resident or (settings["layout"] and mode in ("record", "compare")):
            hashes = {}
            for register in ("residue", "product"):
                path = Path(f"{register}-2053.bin")
                if path.stat().st_size != settings["width"]:
                    raise ValueError("Incorrect long endpoint size")
                hashes[register] = digest(path)
            if report.setdefault("long_hashes", hashes) != hashes:
                raise ValueError("Long reference changed during comparison")
        if mode == "geometric":
            report["geometric_hashes"] = {}
            for register in ("residue", "product", "row1", "row2"):
                path = Path(f"{register}-8581.bin")
                if path.stat().st_size != settings["width"]:
                    raise ValueError("Incorrect geometric endpoint size")
                report["geometric_hashes"][register] = digest(path)


if __name__ == "__main__":
    report = {}
    try:
        trial(report, json.loads(Path("config.json").read_bytes()))
    except Exception:
        report["error"] = traceback.format_exc()[-1400:]
        path = Path("latest.log")
        if path.exists():
            log = path.read_text(errors="replace")
            report["diagnostic"] = log if len(log) <= 6000 else log[:3500] + "\n...\n" + log[-2500:]
    Path("report.tmp").write_text(json.dumps(report))
    os.replace("report.tmp", "report.json")
