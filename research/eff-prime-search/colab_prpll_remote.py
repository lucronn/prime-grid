"""Build and replay an existing checked interval in an isolated CUDA directory."""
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
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def compile_baseline(cutoff):
    # Retarget the old cuFFT main loop to a single interval, skipping the
    # old replay prefix and 64-step suffix. The device code is identical.
    code = Path("colab_prp.cu").read_text()
    header, main = code.split("int main(int argc, char** argv) {")
    main = main.replace("8695", "15479").replace("9271", "15479")
    main = main.replace("restart ? 2 : 3", "restart ? 0 : 3").replace("part < count + 2", "part < count + 1")
    Path("baseline.cu").write_text(header + "int main(int argc, char** argv) {" + main)
    with Path("build.log").open("ab") as log:
        subprocess.run(["nvcc", "-std=c++17", "-O3", "-arch=sm_75", "baseline.cu", "-lcufft", "-o", "baseline"],
                       stdout=log, stderr=subprocess.STDOUT, timeout=min(60, cutoff-time.time()), check=True)


def baseline(cutoff):
    for key, prefix in (("x", ""), ("d", "product-")):
        os.link(f"segment-{prefix}15479.bin", f"{key}-15479.bin")
    start = time.monotonic()
    with Path("baseline.log").open("wb") as log:
        subprocess.run(["./baseline", "17527", "15479"], stdout=log, stderr=subprocess.STDOUT,
                       timeout=min(185, cutoff-time.time()), check=True)
    elapsed = time.monotonic() - start
    lines = Path("baseline.log").read_text().splitlines()
    if len(lines) != 3 or lines[0] != "RESTORED 15479 0.00000000" or lines[2] != "TARGET 17527":
        raise RuntimeError("cuFFT did not restore and complete the interval")
    fields = lines[1].split()
    if fields[:2] != ["CHECK", "17527"] or not 0 <= float(fields[2]) < 0.32:
        raise RuntimeError("cuFFT check failed")
    return dict(baseline_seconds=elapsed, baseline_log=lines, baseline_source=digest("baseline.cu"),
                baseline_hashes={k: digest(f"{k}-17527.bin") for k in ("x", "d")})


def run():
    settings = json.loads(Path("config.json").read_text())
    cutoff = settings["cutoff"] - 20
    source = digest("source.tar.gz")
    if source != settings["archive"]:
        raise ValueError("source digest mismatch")
    with tarfile.open("source.tar.gz") as tar:
        tar.extractall(filter="data")
    if Path("revision").read_text() != "1f58cbc624bc8659f01ee556398bf164f32a500d":
        raise ValueError("wrong PRPLL revision")
    paired = settings["paired"]
    tune = settings.get("tune", False)
    if not paired and not tune:
        # Remove only the advance command's duty-cycle sleep. The streaming
        # worker used in the full comparison already runs at full speed.
        driver = Path("src/main.cpp")
        sleep = "std::this_thread::sleep_for(3 * duration);"
        code = driver.read_text()
        if code.count(sleep) != 1:
            raise ValueError("worker timing code changed")
        driver.write_text(code.replace(sleep, ""))
    compiler = next(c for c in ("g++-13", "g++-12", "g++-11", "g++") if shutil.which(c))
    flags = "-O1 -std=c++20 -DNDEBUG -DCUDA_BACKEND -Isrc/cuda -I/usr/local/cuda/include"
    command = ["make", "-s", "-j2", "CUDA=1", "CXX="+compiler, "CXXFLAGS="+flags,
               "VERSION=1f58cbc624", "LDFLAGS=-L/usr/local/cuda/lib64/stubs"]
    start = time.monotonic()
    with Path("build.log").open("wb") as log:
        subprocess.run(command, timeout=min(350, cutoff-time.time()-80),
                       stdout=log, stderr=subprocess.STDOUT, check=True)
        if tune:
            import colab_prpll_tune as tuning
            tuning.build_parity(command, log, cutoff)
    build_seconds = time.monotonic() - start
    if paired:
        compile_baseline(cutoff)
    while not Path("ready").is_file():
        if time.time() > cutoff - 60:
            raise TimeoutError("missing input")
        time.sleep(1)
    for key, prefix in (("x", ""), ("d", "product-")):
        target = Path(f"segment-{prefix}15479.bin")
        with target.open("wb") as output:
            for i in range(8):
                output.write(Path(f"{key}.{i}").read_bytes())
        if digest(target) != settings["inputs"][key]:
            raise ValueError("incorrect input to replay")
    program = "build-cuda/prpll"
    if tune:
        return dict(source=source, build_seconds=build_seconds, compiler=compiler,
                    inputs=settings["inputs"], trials=tuning.compare(cutoff))
    args = ["stream", "15479", "17527"] if paired else ["advance", "portable", "15479", "2"]
    end = 17527 if paired else 15607
    start = time.monotonic()
    with Path("replay.log").open("wb") as log:
        subprocess.run([program, ".", *args], timeout=min(135, cutoff-time.time()),
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    elapsed = time.monotonic() - start
    hashes = {k: digest(f"segment-{prefix}{end}.bin") for k, prefix in (("x", ""), ("d", "product-"))}
    comparison = baseline(cutoff) if paired else {}
    return dict(source=source, build_seconds=build_seconds, compiler=compiler, binary=digest(program),
                inputs=settings["inputs"], hashes=hashes, seconds=elapsed, log=Path("replay.log").read_text(),
                **comparison)


if __name__ == "__main__":
    try:
        report = run()
    except Exception:
        error = traceback.format_exc()[-1200:]
        for name in ("build.log", "replay.log", "baseline.log"):
            if Path(name).exists():
                error += Path(name).read_text(errors="replace")[-1800:]
        report = dict(error=error)
    Path("report.tmp").write_text(json.dumps(report))
    os.replace("report.tmp", "report.json")
