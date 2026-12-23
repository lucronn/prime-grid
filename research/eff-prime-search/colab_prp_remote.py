"""Run and check the CUDA PRP in a private Colab working directory."""
import hashlib
import json
from pathlib import Path
import subprocess


def digest(name):
    path = Path(name)
    if path.stat().st_size != 41533551:
        raise ValueError("unexpected residue length")
    with path.open("rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


def run():
    config = json.loads(Path("input.json").read_text())
    source = Path("colab_prp.cu")
    if hashlib.sha256(source.read_bytes()).hexdigest() != config["source_sha256"]:
        raise ValueError("source changed in transit")
    anchor = config["start"]
    refs = {name: value for name, value in config["references"].items()
            if int(name[2:-4]) >= anchor}
    for role in ("x", "d"):
        name = f"{role}-{anchor}.bin"
        with Path(name).open("xb") as out:
            for i in range(8):
                out.write(Path(f"{role}-{anchor}.{i}").read_bytes())
        if digest(name) != refs[name]:
            raise ValueError(f"invalid input register {name}")
    architecture = "-arch=sm_" + config["capability"].replace(".", "")
    subprocess.run(["nvcc", "-std=c++17", "-O3", architecture, str(source),
                    "-lcufft", "-o", "prp"], check=True, timeout=60)
    seen = {}
    checks = []
    target = None
    restored = None
    command = ["./prp", str(config["target"]), str(anchor)]
    with subprocess.Popen(command, stdout=subprocess.PIPE, text=True) as proc:
        try:
            for line in proc.stdout:
                print(line.strip(), flush=True)
                fields = line.split()
                if fields[0] == "TARGET":
                    target = int(fields[1])
                    continue
                if fields[0] not in {"RESTORED", "CHECK"}:
                    raise ValueError("unexpected CUDA output")
                step = int(fields[1])
                error = float(fields[2])
                if not 0 <= error < 0.32:
                    raise ValueError("roundoff out of bounds")
                if fields[0] == "RESTORED":
                    if step != anchor or error != 0 or restored is not None or checks:
                        raise ValueError("unexpected checkpoint restore")
                    restored = step
                else:
                    if restored != anchor:
                        raise ValueError("missing checkpoint restore")
                    checks.append([step, error, float(fields[3])])
                for role in ("x", "d"):
                    name = f"{role}-{step}.bin"
                    if name in refs:
                        seen[name] = digest(name)
                        if seen[name] != refs[name]:
                            raise ValueError(f"reference mismatch at {name}")
                if step == 9271 and seen != refs:
                    raise ValueError("incomplete reference comparison")
            proc.wait(timeout=5)
        finally:
            if proc.poll() is None:
                proc.terminate()
    if proc.returncode or not target or seen != refs:
        raise ValueError(f"incomplete PRP run, exit {proc.returncode}")
    hashes = {}
    for step in (target, target + 64):
        for role in ("x", "d"):
            name = f"{role}-{step}.bin"
            hashes[name] = digest(name)
    # The two complete registers at target are transferable. At target+64
    # keep only the comparison hashes for the independent Mac continuation.
    pieces = []
    for role in ("x", "d"):
        data = Path(f"{role}-{target}.bin").read_bytes()
        for start in range(0, len(data), 6 << 20):
            chunk = data[start:start + (6 << 20)]
            name = f"part-{len(pieces):02d}.bin"
            Path(name).write_bytes(chunk)
            pieces.append(hashlib.sha256(chunk).hexdigest())
    report = dict(target=target, restored_step=restored, references=seen, checks=checks, hashes=hashes,
                  pieces=pieces, source_sha256=config["source_sha256"])
    Path("report.tmp").write_text(json.dumps(report))
    Path("report.tmp").replace("report.json")


if __name__ == "__main__":
    try:
        run()
    except BaseException as exc:
        Path("failed").write_text(str(exc))
        raise
