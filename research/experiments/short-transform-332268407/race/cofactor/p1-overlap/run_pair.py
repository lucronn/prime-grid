"""Build and run two checked P-1 searches on one bounded T4 allocation."""
from concurrent.futures import ThreadPoolExecutor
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
from threading import Event
import time

from records.audit import records

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent/"p1-pilot"
sys.path.append(str(PILOT))
import launch as pilot
from launch import controller, digest, replace_once, require
from factor import controls

INPUTS = (340124137, 340125937)
B1, B2 = 10000, 160000
OUT = HERE/"report.json"
DURATION = 1200


def exponent_bytes(p):
    power = 2*p*math.lcm(*range(1,B1+1))
    require(power.bit_length() == 14476, "unexpected stage-one length")
    return power.to_bytes(4*((power.bit_length()+31)//32),"little")


def inputs():
    current = records()
    seeds = json.loads((HERE/"seed.json").read_bytes())
    require(current == json.loads((HERE/"records/audit.json").read_bytes()), "record drift")
    require(len(seeds) == len(current) == len(INPUTS), "incomplete seed list")
    for seed, entry, p in zip(seeds,current,INPUTS):
        require(entry["p"] == seed["p"] == p and seed["prp_word"] == entry["word"], "wrong residue")
        require((seed["base"],seed["b1"],seed["b2"],seed["exponent_bits"]) == (3,B1,B2,14476),
                "wrong bounds or power")
        require([r["bits"] for r in seed["checks"]] == [27,28,29,30], "prefixes missing")
    return seeds


def sources():
    files = pilot.sources()
    # One executable, called in three fresh directories. Retain the pilot's
    # original modulus and bounds only for its sparse x=2 control.
    regs = files["registers.inc"]
    head = regs.index("constexpr unsigned exponent")
    end = regs.index("using Clock")
    regs = regs[:head] + "unsigned exponent;\nsize_t wordCount, bytes;\n" + regs[end:]
    files["registers.inc"] = replace_once(regs,"constexpr u32 top", "const u32 top")
    main = replace_once(files["main.cpp"], "    Task task{};", """
    if (argc != 2) throw std::invalid_argument("expected one exponent or --control");
    bool control = std::string_view(argv[1]) == "--control";
    exponent = control ? 340120457 : number(argv[1]);
    if (!control && exponent != 340124137 && exponent != 340125937)
        throw std::invalid_argument("unexpected exponent");
    wordCount = (exponent + 31) / 32;
    bytes = (exponent + 7) / 8;
    Task task{};""")
    main = replace_once(main, "task.B1 = 15000;", "task.B1 = control ? 15000 : 10000;")
    main = replace_once(main, "task.B2 = 180000;", "task.B2 = control ? 15077 : 160000;")
    main = replace_once(main, "!= 21657", "!= (control ? 21657 : 14476)")
    main = replace_once(main, 'argc == 2 && std::string_view(argv[1]) == "--control"', "control")
    files["main.cpp"] = replace_once(main, '    if (argc != 1) throw std::invalid_argument("expected no arguments");\n', "")
    check = "27 <= k && k <= 29"
    require(files["Gpu.cpp"].count(check) == 2, "unrecognized prefix hooks")
    files["Gpu.cpp"] = files["Gpu.cpp"].replace(check,"27 <= k && k <= 30")
    return files


def package(path):
    src = pilot.RACE/"checked-prpll"
    generated = sources()
    seeds = inputs()
    with tarfile.open(path, "w:gz") as tar:
        def add(name, data):
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info,io.BytesIO(data))

        for name in ("Makefile","genbundle.sh","revision","LICENSE"):
            tar.add(src/name,arcname=name)
        skip = set(generated) | {"bundle.cpp","version.inc"}
        for file in sorted((src/"src").rglob("*")):
            if file.is_file() and not file.name.startswith(".") and file.name not in skip:
                tar.add(file,arcname=file.relative_to(src))
        for name,data in generated.items():
            add("src/"+name,data.encode())
        for seed in seeds:
            add(f"{seed['p']}.le",exponent_bytes(seed["p"]))
        tar.add(HERE/"seed.json",arcname="seed.json")
        tar.add(pilot.CUDA/"remote.py",arcname="build_worker.py")
        tar.add(PILOT/"factor.py",arcname="factor.py")
    require(path.stat().st_size < 5 << 20,"oversize source")


def collect(client, active, stop):
    # Use the contents API while the existing controller handles kernel
    # progress, deadlines and watchdog renewal on its own connection.
    from colab_cli.contents import ContentsClient
    session = client.state.get_session(client.name)
    require(session.endpoint == active["endpoint"], "endpoint changed")
    contents = ContentsClient(session)
    root = "content/eff-mfaktc-band-" + active["notebook"]
    cutoff = active["deadline"] - pilot.transport.RELEASE_RESERVE
    with tempfile.TemporaryDirectory(dir=HERE) as work:
        piece = Path(work)/"piece"
        for p in INPUTS:
            row = None
            while row is None:
                if OUT.exists():
                    report = json.loads(OUT.read_bytes())
                    row = next((t for t in report.get("trials",[]) if t.get("p")==p), None)
                if row is None and (time.time()+12 >= cutoff or stop.wait(1)):
                    return
            for name in ("acc","x"):
                spec = row["files"][name]
                width = (p+7)//8
                require(len(spec["pieces"]) == math.ceil(width/(4 << 20)), "bad chunk count")
                target = f"{p}-{name}"
                partial = Path(work)/target
                with partial.open("wb") as f:
                    for i,expected in enumerate(spec["pieces"]):
                        for attempt in range(3):
                            require(time.time()+12 < cutoff and not stop.is_set(), "transfer cutoff")
                            try:
                                contents.download(f"{root}/{target}-{i}.bin",str(piece))
                                require(digest(piece)==expected,"chunk checksum failed")
                            except Exception:
                                if attempt == 2:
                                    raise
                                continue
                            f.write(piece.read_bytes())
                            break
                require(partial.stat().st_size == width and digest(partial) == spec["sha256"], "export failed")
                partial.replace(HERE/(target+".bin"))
                print("Saved",target,flush=True)


def measure(client, active, archive):
    stop = Event()
    with ThreadPoolExecutor(max_workers=1) as pool:
        fetch = pool.submit(collect,client,active,stop)
        try:
            pilot.measure_gpu(client,active,archive)
            result = json.loads(OUT.read_bytes())
            require(result.get("done") and len(result["gcd"]) == 2,"incomplete GCD results")
            if not fetch.done():
                # Prevent a slow transfer from extending beyond the watchdog lease.
                fetch.result(timeout=45)
            else:
                fetch.result()
        finally:
            stop.set()


def run(archive):
    controller.HERE = HERE
    controller.NAME = "eff-p1-overlap"
    controller.LEDGER = HERE/"budget.json"
    controller.RESULT = OUT
    controller.DURATION = DURATION
    controller.PLANS = []
    controller.measure = measure
    with (HERE/"pair.lock").open("a+") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        controller.run(archive)


if __name__ == "__main__":
    os.umask(0o077)
    for sig in (signal.SIGTERM,signal.SIGHUP):
        signal.signal(sig,lambda *_: sys.exit(128))
    with tempfile.TemporaryDirectory() as tmp:
        archive = Path(tmp)/"source.tar.gz"
        package(archive)
        print("Source bytes",archive.stat().st_size,flush=True)
        if sys.argv[1:] == ["--check"]:
            controls()
            with tarfile.open(archive) as tar:
                tar.extractall(path=tmp,filter="data")
            subprocess.run(["nice","-n","18","clang++","-std=c++20","-DMETAL_BACKEND","-Isrc/metal",
                            "-fsyntax-only","src/main.cpp"],cwd=tmp,check=True)
        elif sys.argv[1:] == ["--run"]:
            run(archive)
        else:
            raise SystemExit("usage: run_pair.py --check | --run")
