#!/bin/zsh
set -eu
umask 077
project_dir=${0:A:h}
exec /opt/homebrew/bin/python3.13 -B - "$project_dir" <<'PY'
import fcntl, os, plistlib, re, subprocess, sys, tempfile, time
from pathlib import Path

project = Path(sys.argv[1])
root = Path.home() / "Library/Application Support/eff-prime-search"
stage, band = root / "prp-332268407", root / "mfakto-78"
installation = (stage / "install.lock").open("a")
fcntl.flock(installation, fcntl.LOCK_EX)
sys.path[:0] = [str(project), str(band), str(root / "prmers-handoff/vendor")]
import ll_terminal
import prmers_handoff as h
import screened_prp_worker as worker
from tf_chain import native_active

domain = f"gui/{os.getuid()}"
label = "local.eff-prime.prp332268407"
old_service = f"{domain}/local.eff-prime.tf344700023.band78"
service = f"{domain}/{label}"
plist = Path.home() / "Library/LaunchAgents" / (label + ".plist")
wrapper = band / "run-followup.zsh"
old_sha = "67198e286fda1d46d0450c48946c2161512d302ef480f4fe1866a57e03d5c315"
new_sha = h.digest(project / "screened_prp_band78.zsh")

def atomic(path, payload, mode):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        os.fchmod(f.fileno(), mode)
        f.write(payload)
        f.flush()
        os.fsync(f.fileno())
    os.replace(f.name, path)

def job(target):
    return subprocess.run(["/bin/launchctl", "print", target], text=True, capture_output=True)

def pid(info):
    found = re.search(r"^\s*pid = (\d+)$", info.stdout, re.M)
    return int(found[1]) if found else None

def launch(*args):
    subprocess.run(["/bin/launchctl", *args], check=True, timeout=60)

config = {"Label": label, "ProgramArguments": ["/bin/zsh", str(stage / "screened_prp.zsh")],
          "WorkingDirectory": str(stage), "Nice": 10, "RunAtLoad": True,
          "KeepAlive": {"SuccessfulExit": False}, "ThrottleInterval": 300, "ExitTimeOut": 600,
          "StandardOutPath": str(stage / "worker.log"), "StandardErrorPath": str(stage / "worker.err")}
if plist.exists() and plistlib.loads(plist.read_bytes()) != config:
    raise SystemExit(f"Unexpected existing job at {plist}")
if (stage / "queue.json").exists():
    if h.digest(wrapper) != new_sha or not plist.exists():
        raise SystemExit("The recorded queue and installed jobs disagree")
    if job(service).returncode and not (stage / "determination.json").exists():
        launch("bootstrap", domain, str(plist))
    print("Screened PRP already queued.", flush=True)
    sys.exit(0)

original = h.read_json(stage / "independent-prefix.json")
fresh = h.read_json(stage / "fresh.json")
p = 332268407
native = stage / f"m_{p}.ckpt"
if (not original or not fresh or original["exponent"] != p or fresh["exponent"] != p
        or original["native_sha256"] != fresh["checkpoint_sha256"] or h.digest(native) != original["native_sha256"]
        or worker.checkpoint_step(native, p, original["verified_step"], fresh["native_bytes"]) != original["live_step"]):
    raise SystemExit("The on-disk seed differs from the independently compared checkpoint")
archive = stage / "qualified-origin.ckpt"
if not archive.exists():
    h.clone(native, archive)
if h.digest(archive) != original["native_sha256"]:
    raise SystemExit("The archived seed differs from its receipt")
for name, expected in h.RUNTIME.items():
    if h.digest(root / "prmers-ll" / name) != expected:
        raise SystemExit(f"Unrecognized native runtime file {name}")
for name in ("screened_prp_worker.py", "prime_public_result.py", "ll_terminal.py", "prmers_handoff.py",
             "tf_chain.py", "ll_prefix.py", "prmers-target-import.py", "verify_prp_proof.py", "screened_prp.zsh"):
    atomic(stage / name, (project / name).read_bytes(), 0o700 if name.endswith(".zsh") else 0o600)

# Only the idle band-78 supervisor changes. Its native child must not be interrupted.
info = job(old_service)
old_pid = pid(info)
if (info.returncode or old_pid is None or f"working directory = {band}" not in map(str.strip, info.stdout.splitlines())
        or h.digest(wrapper) not in (old_sha, new_sha) or native_active(band)
        or (band / "worktodo.txt").read_text().splitlines() != [f"Factor={h.P},77,78"]):
    raise SystemExit("Band 78 is not waiting at the requested insertion point")
backup = stage / "original-band78.zsh"
if h.digest(wrapper) == old_sha:
    atomic(backup, wrapper.read_bytes(), 0o700)
if not backup.is_file() or h.digest(backup) != old_sha:
    raise SystemExit("Missing original band-78 start script")

try:
    atomic(plist, plistlib.dumps(config), 0o600)
    atomic(wrapper, (project / "screened_prp_band78.zsh").read_bytes(), 0o700)
    if native_active(band) or pid(job(old_service)) != old_pid:
        raise RuntimeError("The band-78 supervisor changed during installation")
    launch("kickstart", "-k", old_service)
    for _ in range(50):
        new_pid = pid(job(old_service))
        if new_pid and new_pid != old_pid:
            break
        time.sleep(.2)
    else:
        raise RuntimeError("Band-78 waiting supervisor did not restart")
    if native_active(band):
        raise RuntimeError("Band 78 acquired the GPU during installation")
    if job(service).returncode:
        launch("bootstrap", domain, str(plist))
    for _ in range(120):
        gate = h.read_json(stage / "gate.json")
        if (gate and pid(job(service))) or (stage / "determination.json").exists():
            break
        time.sleep(.25)
    else:
        raise RuntimeError("Screened PRP did not reach the queue")
    h.write_json(stage / "queue.json", {"exponent": p, "utc": ll_terminal.utc(), "platform": "local Apple M4",
                 "after": "M344700023 band 77", "before": "M344700023 band 78",
                 "seed_step": original["verified_step"], "seed_sha256": original["native_sha256"],
                 "assignment": "local, unreserved", "launchd_label": label})
except BaseException:
    if not job(service).returncode:
        subprocess.run(["/bin/launchctl", "bootout", service], capture_output=True)
    if plist.exists():
        os.replace(plist, stage / "unloaded-prp.plist")
    atomic(wrapper, backup.read_bytes(), 0o700)
    if not native_active(band):
        launch("kickstart", "-k", old_service)
    raise
print("Queued", p, "after band 77. Gate:", h.read_json(stage / "gate.json"), flush=True)
PY
