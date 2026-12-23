"""Build and compare full-size checked replays. Only the Mac holds the reference hashes."""
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import time


PLANS = [
    ("baseline", "1:512:9:1K:101"),
    ("pipeline", "1:512:9:1K:101"),
    ("parity", "1:512:8:1K:101"),
    ("pipeline", "1:1K:9:512:202"),
    ("pipeline", "1:512:9:1K:202"),
    ("pipeline", "4:1K:7:512:101"),
    ("pipeline", "2:1K:10:512:101"),
]
ENDPOINTS = ("15607", "17527", "19575")
REGISTERS = {"x": "", "d": "product-"}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def references_for(work):
    cpu = work / "cpu-dwt/checked-15607"
    stream = work / "idle-stream"
    refs = {"15607": json.loads((cpu / "receipt.json").read_bytes())["hashes"]}
    for step in ENDPOINTS[1:]:
        receipt = stream / f"checked-{int(step):09d}.json"
        refs[step] = json.loads(receipt.read_bytes())["hashes"]
        for key, prefix in REGISTERS.items():
            if digest(stream / f"segment-{prefix}{step}.bin") != refs[step][key]:
                raise ValueError(f"Mac reference changed at {step}")
    for key in REGISTERS:
        if digest(cpu / f"end-{key}.bin") != refs["15607"][key]:
            raise ValueError("CPU reference changed")
    return refs


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"unexpected PRPLL source near {old}")
    return text.replace(old, new)


def header(source, parity):
    body, run = source.split("int run(int argc, char** argv) {")
    main = run[run.index("int main(int argc, char** argv) {"):]
    if parity:
        body = "#define PARITY_WORKER\n" + body
        body = replace_once(body, "if (i % 8 == 0 || i == count)", "if (i == count)")
    else:
        # After a fused carry the next width transform is already in buf1.
        # modMul consumes that transform and preserves the middle transform.
        body = replace_once(body, "    bool paced;", "    bool paced;\n    bool pipeline = false;")
        body = replace_once(body, """            squares(gpu.bufData, block);
            if (k == end) gpu.bufStage << gpu.bufCheck;
            gpu.modMul(gpu.bufCheck, gpu.bufData);""", """            if (k == end) gpu.bufStage << gpu.bufCheck;
            if (pipeline) {
                if (gpu.useLongCarry || control) throw std::runtime_error("unsupported pipeline");
                auto lead = k == start + block ? Gpu::LEAD_NONE : Gpu::LEAD_MIDDLE;
                for (unsigned i = 1; i <= block; ++i) {
                    auto next = k == end && i == block ? Gpu::LEAD_NONE : Gpu::LEAD_WIDTH;
                    gpu.square(gpu.bufData, gpu.bufData, lead, next);
                    lead = next;
                }
                gpu.modMul(gpu.bufCheck, gpu.bufData, lead);
            } else {
                squares(gpu.bufData, block);
                gpu.modMul(gpu.bufCheck, gpu.bufData);
            }""")
    return body + "\nint run(int argc, char** argv);\n" + main


def add_workers(archive, race):
    archive.add(Path(__file__), arcname="colab_prpll_tune.py")
    archive.add(Path(__file__).with_suffix(".cpp"), arcname="src/main.cpp")
    for src, name in ((race / "checked-prpll.cpp", "src"), (race / "parity/worker.cpp", "parity")):
        content = header(src.read_text(), name == "parity").encode()
        info = tarfile.TarInfo(name + "/checked.inc")
        info.size = len(content)
        archive.addfile(info, io.BytesIO(content))
    for file in ("fftp.cl", "carry.cl", "carryinc.cl", "carryfused.cl"):
        archive.add(race / "parity" / file, arcname="parity/" + file)


def build_parity(command, log, cutoff):
    # Reuse the host object files. The new driver and kernel bundle have
    # different argument layouts, so link them into a separate executable.
    shutil.move("build-cuda/prpll", "standard")
    for path in Path("parity").glob("*.cl"):
        shutil.copyfile(path, Path("src/cl") / path.name)
    shutil.copyfile("parity/checked.inc", "src/checked.inc")
    Path("src/main.cpp").touch()
    subprocess.run(command, timeout=min(60, cutoff-time.time()), stdout=log,
                   stderr=subprocess.STDOUT, check=True)
    shutil.move("build-cuda/prpll", "short")


def compare(cutoff):
    trials = []
    for i, (mode, plan) in enumerate(PLANS):
        if time.time() + 45 > cutoff:
            break
        Path("progress").write_text(f"plan {i+1}/{len(PLANS)} {mode} {plan}")
        # Separate directories exclude stale endpoints and cached kernels
        # compiled against a different parity-buffer layout.
        folder = Path(f"trial-{i}")
        folder.mkdir()
        for prefix in REGISTERS.values():
            name = f"segment-{prefix}15479.bin"
            os.link(name, folder / name)
        program = Path("short" if mode == "parity" else "standard").resolve()
        row = dict(mode=mode, plan=plan, binary=digest(program))
        trials.append(row)
        try:
            result = subprocess.run([str(program), ".", plan, mode], cwd=folder,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    timeout=min(75, cutoff-time.time()), text=True)
        except subprocess.TimeoutExpired:
            row["error"] = "replay timeout"
            continue
        if result.returncode:
            row["error"] = result.stdout[-1400:]
            continue
        row["log"] = result.stdout
        row["hashes"] = {
            step: {key: digest(folder / f"segment-{prefix}{step}.bin")
                   for key, prefix in REGISTERS.items()} for step in ENDPOINTS
        }
    return trials


def verify(report, references):
    times = {}
    for i, row in enumerate(report["trials"]):
        mode, plan = PLANS[i]
        if (row["mode"], row["plan"]) != (mode, plan):
            raise ValueError("unexpected plan")
        if "error" in row:
            print(mode, plan, row["error"][-400:])
            continue
        log = row["log"].splitlines()
        passes = [s for s in log if s.startswith("PASS checked segment ")]
        if (row["hashes"] != references or log.count("PASS cumulative base-3 Gerbicz identity") != 3
                or passes != [f"PASS checked segment {start}..{end}"
                              for start, end in zip((15479, 15479, 17527), ENDPOINTS)]):
            raise ValueError(f"incorrect output for {mode} {plan}")
        if mode == "parity":
            corrections = re.findall(r"PARITY corrections=(\d+) near_limit=0\n", row["log"])
            if len(corrections) != 3 or corrections[1:] != ["2407", "2409"]:
                raise ValueError("parity counts disagree with Mac")
        timings = [s.split() for s in log if s.startswith("SECONDS ")]
        seconds = [float(t[2]) for t in timings]
        if tuple(t[1] for t in timings) != ENDPOINTS[1:] or not all(0 < t < 75 for t in seconds):
            raise ValueError("missing timing")
        times[f"{mode} {plan}"] = seconds
    baseline = times[" ".join(PLANS[0])]
    best = min(times, key=lambda k: sum(times[k]))
    return dict(times=times, best=best, speedup=sum(baseline)/sum(times[best]),
                ms_per_checked_update=1000*sum(times[best])/4096)
