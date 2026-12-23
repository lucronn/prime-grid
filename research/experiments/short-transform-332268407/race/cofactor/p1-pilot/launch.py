"""Package one native PRPLL P-1 job. No allocation unless invoked with --run."""
import base64
import fcntl
import io
import json
import math
import os
from pathlib import Path
import signal
import subprocess
import sys
import tarfile
import tempfile
import time

HERE = Path(__file__).resolve().parent
RACE = HERE.parents[1]
CUDA = RACE / "broad-screen/cuda"
sys.path.insert(0, str(CUDA))
import controller
from controller import digest, replace_once, require, transport
from records.audit import records

SEED = HERE.parent / "wide/b75/seed.json"
P = 340120457
WIDTH = (P + 7) // 8
BUDGET = HERE / "budget.json"
GPU = HERE / "report.json"
FINAL = HERE / "gcd.json"
measure_gpu = controller.measure


def sources():
    src = RACE / "checked-prpll/src"
    original = RACE / "checked-prpll.cpp"
    require(digest(src / "main.cpp") == digest(original), "worker changed")
    driver = original.read_text()
    registers = driver.split("void expect(")[0]
    registers = replace_once(registers, "332268407;", str(P) + ";")
    registers = replace_once(registers, " && phase == 55", "")
    main = driver[driver.index("int main(int argc, char** argv)"):]
    # Flush only the three prefix residues. The lifting and checks are native PRPLL.
    before, stage = (src / "Gpu.cpp").read_text().split("PM1Result Gpu::pm1Stage1(")
    stage = replace_once(stage, "bool const doLog = k % args.logStep == 0;",
                         "bool const doLog = (27 <= k && k <= 29) || k % args.logStep == 0;")
    point = "square(bufData, bufData, leadIn, leadOut, mul3);\n        leadIn = leadOut;"
    stage = replace_once(stage, point, point + """
        if (27 <= k && k <= 29) {
          extern void snapshot(u64, Words);
          snapshot(k, readData());
        }""")
    stage2 = (src / "Stage2.cpp").read_text()
    point = "pm1::Stage2Plan const plan = pm1::planStage2(B1, B2, D, M, kWindow);"
    stage2 = replace_once(stage2, point, point + """
  extern void recordPlan(const pm1::Stage2Plan&);
  recordPlan(plan);""")
    return {"main.cpp": (HERE/"driver.cpp").read_text(),
            "registers.inc": registers + "\n}\n", "main.inc": main,
            "Gpu.cpp": before + "PM1Result Gpu::pm1Stage1(" + stage, "Stage2.cpp": stage2}


def package(path):
    src = RACE / "checked-prpll"
    generated = sources()
    seed = json.loads(SEED.read_bytes())
    require(records()["word"] == seed["prp_word"] and seed["p"] == P, "wrong residue")
    power = 2 * P * math.lcm(*range(1, 15001))
    require(power.bit_length() == seed["exponent_bits"] == 21657, "unexpected power")
    with tarfile.open(path, "w:gz") as tar:
        def add(name, data):
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))

        for name in ("Makefile", "genbundle.sh", "revision", "LICENSE"):
            tar.add(src / name, arcname=name)
        for file in sorted((src/"src").rglob("*")):
            if file.is_file() and not file.name.startswith(".") and file.name not in generated and file.name not in ("bundle.cpp", "version.inc"):
                tar.add(file, arcname=file.relative_to(src))
        for name, data in generated.items():
            add("src/" + name, data.encode())
        add("expected.le", power.to_bytes(2708, "little"))
        tar.add(SEED, arcname="seed.json")
        tar.add(CUDA/"remote.py", arcname="build_worker.py")
        tar.add(HERE/"factor.py", arcname="factor.py")
    require(path.stat().st_size < 5 << 20, "oversize source")


def measure(client, active, archive):
    from colab_cli.contents import ContentsClient
    measure_gpu(client, active, archive)
    result = json.loads(GPU.read_bytes())
    require(result.get("done") and "files" in result, "no final GPU result")
    cutoff = active["deadline"] - transport.RELEASE_RESERVE
    session = client.state.get_session(client.name)
    require(session.endpoint == active["endpoint"], "endpoint changed")
    contents = ContentsClient(session)
    folder = "content/eff-mfaktc-band-" + active["notebook"]
    check = client.prefix(active) + f"""
os.kill(int((folder/"armed").read_text()), 0)
(folder/"lease.tmp").write_text(str(min({cutoff!r},time.time()+85)))
(folder/"lease.tmp").replace(folder/"lease")
if (folder/"gcd.json").is_file():
    print("GCD "+base64.b64encode((folder/"gcd.json").read_bytes()).decode())
"""

    def poll():
        require(time.time()+12 < cutoff, "GCD or transfer time limit")
        try:
            status = client.remote(active, check, 18)
        except (subprocess.TimeoutExpired, ValueError):
            return
        for line in status.splitlines():
            if line.startswith("GCD ") and not FINAL.exists():
                final = json.loads(base64.b64decode(line[4:]))
                transport.save(FINAL, final)
                print("Final GCD", final, flush=True)

    print("GPU stages finished, GCD running on Colab CPU", flush=True)
    last_poll = 0
    for name in ("acc", "x"):
        spec = result["files"][name]
        require(len(spec["pieces"]) == math.ceil(WIDTH / (4 << 20)), "unexpected chunk count")
        pending = HERE / (name + ".partial")
        with tempfile.TemporaryDirectory() as tmp, pending.open("wb") as out:
            for i, expected in enumerate(spec["pieces"]):
                piece = Path(tmp) / "piece"
                for attempt in range(3):
                    if time.time() - last_poll > 22:
                        poll()
                        last_poll = time.time()
                    try:
                        contents.download(f"{folder}/{name}-{i}.bin", str(piece))
                        require(digest(piece) == expected, "piece hash mismatch")
                    except Exception:
                        if attempt == 2:
                            raise
                        continue
                    out.write(piece.read_bytes())
                    break
        require(pending.stat().st_size == WIDTH and digest(pending) == spec["sha256"], "broken export")
        pending.replace(HERE / (name + ".bin"))
        print("Saved", name, WIDTH, flush=True)
    while not FINAL.exists():
        poll()
        if not FINAL.exists():
            time.sleep(10)
    require("error" not in json.loads(FINAL.read_bytes()), "GCD failed")


def run(archive):
    controller.HERE = HERE
    controller.NAME = "eff-p1-340120457"
    controller.LEDGER = BUDGET
    controller.RESULT = GPU
    controller.DURATION = 1200
    controller.PLANS = []
    controller.measure = measure
    with (HERE/"pilot.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        controller.run(archive)


if __name__ == "__main__":
    os.umask(0o077)
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, lambda *_: sys.exit(128))
    with tempfile.TemporaryDirectory() as tmp:
        archive = Path(tmp)/"source.tar.gz"
        package(archive)
        print("Source bytes", archive.stat().st_size, flush=True)
        if sys.argv[1:] == ["--check"]:
            with tarfile.open(archive) as tar:
                tar.extractall(path=tmp, filter="data")
            subprocess.run(["nice", "-n", "18", "clang++", "-std=c++20", "-DMETAL_BACKEND",
                            "-Isrc/metal", "-fsyntax-only", "src/main.cpp", "src/Gpu.cpp", "src/Stage2.cpp"],
                           cwd=tmp, check=True)
        elif sys.argv[1:] == ["--run"]:
            run(archive)
        else:
            raise SystemExit("usage: launch.py --check | --run")
