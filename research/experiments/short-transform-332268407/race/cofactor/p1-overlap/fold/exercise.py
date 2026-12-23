"""Bounded T4 comparison: archived replay, fresh stock run, fresh folded search."""
from concurrent.futures import ThreadPoolExecutor
import fcntl
import io
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tarfile
import tempfile
from threading import Event
import time

from public.check import record, P
from preflight import HERE, PAIR, worker, read, replace_once, require
import run_pair
from run_pair import controller, pilot, digest, exponent_bytes

OLD = 340124137
REGISTER = PAIR/f"{OLD}-x.bin"
REPORT = HERE/"report.json"
BUDGET = HERE/"budget.json"


def references():
    public = record()
    old = read(PAIR/"audit.json")["jobs"][0]
    require(old["p"] == OLD and old["x"]["sha256"] == digest(REGISTER), "old register changed")
    original = run_pair.inputs()[0]
    fresh = read(HERE/"reference_seed.json")
    require(fresh["p"] == public["p"] == P and fresh["prp_word"] == public["word"],"wrong fresh target")
    for seed in (original,fresh):
        require((seed["base"],seed["b1"],seed["b2"],seed["exponent_bits"])==(3,10000,160000,14476)
                and [v["bits"] for v in seed["checks"]]==[27,28,29,30],"wrong seed")
    pre = read(HERE/"preflight.json")
    require(all(digest(HERE/name)==value for name,value in pre["hashes"].items()),"preflight changed")
    return dict(seeds=[original,fresh],hash=old["x"]["sha256"],
                carries={str(s["p"]):s["h"] for s in pre["samples"] if s["p"] in (OLD,P)})


def driver():
    files = worker()
    main = files["main.cpp"]
    main = replace_once(main,"340125937",str(P))
    main = replace_once(main,'if (argc != 2) throw std::invalid_argument("expected one exponent or --control");',
                        """const bool native = argc==3 && std::string_view(argv[2])=="--native";
    if (argc!=2 && !native) throw std::invalid_argument("unexpected mode");""")
    main = replace_once(main,"    auto start = Clock::now();","    Gcd gcd(shared);\n    auto start = Clock::now();")
    main = replace_once(main,"auto first = CheckedBlock{*gpu}.run(power);",
                        "auto first = native ? gpu->pm1Stage1(task,gcd) : CheckedBlock{*gpu}.run(power);")
    main = replace_once(main,"    auto second = Stage2::run", """
    if (native || exponent==340124137) return 0;
    if (loadValue("../native/x.bin") != first.x)
        throw std::runtime_error("full register differs from native run");
    std::printf("MATCH NATIVE %zu\\n",bytes);
    auto second = Stage2::run""")
    # The CUDA queue tracks outstanding work itself, as in Gpu::pm1Stage1.
    main = replace_once(main,"                gpu.queue.finish();", """
                if ((k-Fold::prefix)%(16*Fold::length)==0)
                    std::printf("QUEUED %u\\n",k);""")
    main = replace_once(main,"        auto final = gpu.readData();", """
        auto [sq, mul] = gpu.readROE();
        if (!(sq.max <= 0.4 && mul.max <= 0.4))
            throw std::runtime_error("roundoff outside the stage-two limit");
        std::printf("ROUND %.8f %.8f\\n",double(sq.max),double(mul.max));
        auto final = gpu.readData();""")
    files["main.cpp"] = main
    return main


def package(archive):
    ref = references()
    base = archive.parent/"base.tar.gz"
    run_pair.package(base)
    changed = {"src/main.cpp":driver().encode(),"src/Fold.h":(HERE/"Fold.h").read_bytes(),
               "pair_worker.py":(PAIR/"remote.py").read_bytes(),
               "seed.json":json.dumps(ref).encode(),f"{P}.le":exponent_bytes(P)}
    with tarfile.open(base) as src, tarfile.open(archive,"w:gz") as out:
        for member in src:
            if member.name not in changed and member.name!="340125937.le":
                out.addfile(member,src.extractfile(member))
        for name,data in changed.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            out.addfile(info,io.BytesIO(data))
    require(archive.stat().st_size < (5<<20),"archive size")


def transfer(client,active,stop):
    from colab_cli import contents
    session = client.state.get_session(client.name)
    require(session.endpoint == active["endpoint"],"endpoint changed")
    contents.REQUEST_TIMEOUT = (10,30)
    api = contents.ContentsClient(session)
    root = "content/eff-mfaktc-band-" + active["notebook"]
    with tempfile.TemporaryDirectory() as work, REGISTER.open("rb") as original:
        tmp = Path(work)/"part.bin"
        i = 0
        while data := original.read(4<<20):
            tmp.write_bytes(data)
            for attempt in range(3):
                require(not stop.is_set() and time.time()+40 < active["deadline"]-pilot.transport.RELEASE_RESERVE,
                        "control upload deadline")
                try:
                    api.upload(str(tmp),f"{root}/input-{i}.bin")
                    break
                except Exception:
                    if attempt==2:
                        raise
            i += 1
    print("Uploaded reference bytes",REGISTER.stat().st_size,flush=True)
    # Use the prior per-chunk checks with a new output directory and a single input.
    run_pair.HERE = HERE
    run_pair.OUT = REPORT
    run_pair.INPUTS = (P,)
    run_pair.collect(client,active,stop)


def measure(client,active,archive):
    stop = Event()
    with ThreadPoolExecutor(max_workers=1) as pool:
        task = pool.submit(transfer,client,active,stop)
        try:
            pilot.measure_gpu(client,active,archive)
            report = read(REPORT)
            require(report.get("done") and len(report["gcd"])==1,"unfinished job")
            task.result(timeout=42)
        finally:
            stop.set()


def run(archive):
    controller.HERE = HERE
    controller.NAME = "eff-check-340127537"
    controller.LEDGER = BUDGET
    controller.RESULT = REPORT
    controller.DURATION = 1200
    controller.PLANS = []
    controller.measure = measure
    with (HERE/"fold.lock").open("a+") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        controller.run(archive)


if __name__=="__main__":
    os.umask(0o077)
    for sig in (signal.SIGTERM,signal.SIGHUP):
        signal.signal(sig,lambda *_: sys.exit(128))
    with tempfile.TemporaryDirectory() as work:
        archive = Path(work)/"source.tar.gz"
        package(archive)
        if sys.argv[1:] == ["--check"]:
            with tarfile.open(archive) as tar:
                tar.extractall(path=work,filter="data")
            subprocess.run(["nice","-n","18","clang++","-std=c++20","-DMETAL_BACKEND","-Isrc/metal",
                            "-fsyntax-only","src/main.cpp"],cwd=work,check=True)
            print("Checked driver, archive bytes",archive.stat().st_size)
        elif sys.argv[1:] == ["--run"]:
            run(archive)
        else:
            raise SystemExit("usage: exercise.py --check | --run")
