"""Recompute the missing registers once, retaining the first-stage timing."""
import json
from hashlib import sha256
from pathlib import Path
import tarfile
import traceback


def run(report):
    config = json.loads(Path("config.json").read_bytes())
    if config["plans"] or sha256(Path("source.tar.gz").read_bytes()).hexdigest() != config["archive"]:
        raise ValueError("unexpected job")
    with tarfile.open("source.tar.gz") as tar:
        tar.extract("build_worker.py", filter="data")
    from build_worker import run as build, publish
    build(report)
    from pair_worker import control, export, gpu_job
    from comparison import check_fold
    ref = json.loads(Path("seed.json").read_bytes())
    fresh = ref["seeds"][1]
    p = fresh["p"]
    folder = Path(str(p))
    program = Path("build-cuda/prpll").resolve()
    stop = config["cutoff"] - 12

    def update(label):
        report["running"] = label
        if label.endswith("stage 2") and "first" not in report:
            log = (folder/"gpu.log").read_text()
            if "CHECKED ONE" in log:
                x = (folder/"x.bin").read_bytes()
                summary = dict(p=p, log=log, sha256=sha256(x).hexdigest(), low64=x[-8:].hex())
                if len(x) != fresh["bytes_per_residue"] or summary["sha256"] != ref["native_hash"]:
                    raise ValueError("native register hash mismatch")
                check_fold(summary,ref)
                report["first"] = summary
        publish(report)

    update("sparse control")
    report["control"] = control(program,stop)
    row = gpu_job(program,fresh,report,stop,update)
    first = report["first"]
    if not row["log"].startswith(first["log"]):
        raise ValueError("first-stage transcript changed")
    row["files"] = {name:export(folder/(name+".bin"),p) for name in ("acc","x")}
    row.update(sha256=first["sha256"], low64=first["low64"], hashed_bytes=fresh["bytes_per_residue"])
    if row["files"]["x"]["sha256"] != first["sha256"]:
        raise ValueError("first-stage value changed")
    report["trials"].append(row)
    report.pop("running")


if __name__ == "__main__":
    report = {}
    try:
        run(report)
    except Exception:
        report["error"] = traceback.format_exc()[-1600:]
    report["done"] = True
    Path("pending").write_text(json.dumps(report))
    Path("pending").replace("report.json")
