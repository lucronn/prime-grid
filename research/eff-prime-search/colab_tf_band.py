"""Run the paid 80–81 bit band only with an explicit 33-CU authorization."""

import argparse
import base64
import fcntl
import json
import math
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time
import uuid

from colab_tf_band_evidence import BAND_DIR, GPU, ROOT, commit, decode_batch, replay, require, seed, tf


PROJECT = Path(__file__).resolve().parent
CLI = Path.home() / ".local/bin/colab"
LIMIT = 33.0
RATE_CEILING = 9.60       # The benchmark reported 9.59 CU/h to two decimal places.
RELEASE_RESERVE = 150
SLICE_TIME = 360
OVERHEAD = 80             # Startup, completion of the current class and transport
NAME = "eff-m344700023-tf80-81"


def save(path, item):
    tf.atomic(path, (json.dumps(item, indent=2, allow_nan=False) + "\n").encode())
    fd = os.open(path.parent, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def live_factor():
    from pminus1_stage2 import find_factor
    return find_factor(ROOT, tf.P)


def payload_text(name):
    return base64.b64encode((PROJECT / name).read_bytes()).decode("ascii")


class Colab:
    """Colab CLI transport, with an explicit notebook identity for allocation recovery."""

    def __init__(self, name=NAME, gpu="A100"):
        self.name = name
        os.environ["COLAB_CLI_REQUEST_TIMEOUT"] = "9"
        os.environ["COLAB_CLI_ASSIGN_RETRIES"] = "0"
        from colab_cli.common import state
        from colab_cli.commands.session import resolve_runtime_options
        self.state = state
        self.options = resolve_runtime_options(gpu=gpu)

    def meter(self):
        info = self.state.client.get_consumption_user_info()
        endpoints = [assignment.endpoint for assignment in self.state.client.list_assignments()]
        values = (info.paid_compute_units_balance, info.consumption_rate_hourly, info.assignments_count)
        require(all(math.isfinite(v) and v >= 0 for v in values), "invalid Colab metering")
        return {"balance": values[0], "rate": values[1], "count": values[2], "endpoints": endpoints}

    def create(self, active):
        from colab_cli.state import SessionState
        variant, accelerator, shape = self.options
        require(self.name not in self.state.store.list(), "Colab session name already in use")
        res = self.state.client.assign(uuid.UUID(active["notebook"]), variant, accelerator, shape)
        info = res.runtime_proxy_info
        self.state.store.add(SessionState(name=self.name, endpoint=res.endpoint, token=info.token, url=info.url,
                                          token_expires_at=info.expires_at(), variant=variant.value,
                                          accelerator=accelerator.value, machine_shape=shape.name))
        return res.endpoint

    def lookup(self, active):
        # GET on the same notebook id is read-only. An unallocated request returns a token.
        from colab_cli.client import Assignment
        result = self.state.client._get_assignment(uuid.UUID(active["notebook"]), *self.options)
        return result.endpoint if isinstance(result, Assignment) else None

    def stop(self, endpoint):
        self.state.client.unassign(endpoint)

    def forget(self, endpoint):
        cached = self.state.store.list().get(self.name)
        if cached and endpoint == cached.endpoint:
            self.state.store.remove(self.name)

    def remote(self, active, code, seconds):
        require(self.state.store.list()[self.name].endpoint == active["endpoint"], "session name changed")
        with tempfile.TemporaryDirectory() as tmp:
            script = Path(tmp) / "execute.py"
            script.write_text(code)
            result = subprocess.run([str(CLI), "exec", "-s", self.name, "-f", str(script), "--timeout", str(seconds)],
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                    timeout=seconds + 8)
        require(result.returncode == 0, "Colab execution failed: " + result.stdout[-600:])
        return result.stdout

    def prefix(self, active):
        folder = "/content/eff-mfaktc-band-" + active["notebook"]
        return ("import base64, json, os, subprocess, sys, time\nfrom pathlib import Path\n"
                f"folder = Path({folder!r})\nfolder.mkdir(exist_ok=True)\n")

    def arm(self, active, gpu=GPU, capability="8.0"):
        cutoff = active["deadline"] - RELEASE_RESERVE
        code = self.prefix(active) + f"""
assert os.environ.get("TBE_RUNTIME_ADDR") and time.time() < {cutoff!r}
watch = folder / "watchdog.py"
watch.write_bytes(base64.b64decode({payload_text("colab_tf_band_watchdog.py")!r}))
(folder / "lease").write_text(str(min(time.time() + 100, {cutoff!r})))
with (folder / "watchdog.log").open("ab") as log:
    proc = subprocess.Popen([sys.executable, str(watch), str(folder), str({cutoff!r})],
                            stdin=subprocess.DEVNULL, stdout=log, stderr=log, start_new_session=True, close_fds=True)
for _ in range(40):
    if (folder / "armed").exists() and (folder / "armed").read_text() == str(proc.pid) and proc.poll() is None:
        break
    time.sleep(.1)
else:
    raise RuntimeError("watchdog failed to arm")
inventory = subprocess.check_output(["nvidia-smi", "-i", "0", "--query-gpu=name,compute_cap",
                                     "--format=csv,noheader"], text=True, timeout=8).strip()
if [field.strip() for field in inventory.split(",")] != [{gpu!r}, {capability!r}]:
    raise RuntimeError("unexpected GPU hardware: " + inventory)
print("TF_WATCHDOG_ARMED", flush=True)
"""
        require("TF_WATCHDOG_ARMED" in self.remote(active, code, 36).splitlines(), "runtime watchdog unconfirmed")

    def batch(self, active, prior, seconds):
        cutoff = active["deadline"] - RELEASE_RESERVE
        # A fresh slice directory makes the exported native checkpoint unambiguous.
        code = self.prefix(active) + f"""
assert time.time() + {seconds + OVERHEAD} <= {cutoff!r} + 2
os.kill(int((folder / "armed").read_text()), 0)
tmp = folder / "lease.tmp"
tmp.write_text(str(min({cutoff!r}, time.time() + {seconds + OVERHEAD + 20})))
tmp.replace(folder / "lease")
bench = folder / "colab_tf_benchmark.py"
bench.write_bytes(base64.b64decode({payload_text("colab_tf_benchmark.py")!r}))
sys.path.insert(0, str(folder))
import colab_tf_benchmark as tf
work = folder / "batch-{prior.count+1:04d}"
work.mkdir()
for asset in folder.glob("mfaktc-*.zip"):
    os.link(asset, work / asset.name)
report = tf.run(root=work, seconds={seconds}, hard_seconds={seconds+40}, checkpoint={prior.checkpoint!r})
for asset in work.glob("mfaktc-*.zip"):
    if not (folder / asset.name).exists():
        os.link(asset, folder / asset.name)
logs, receipts = list(work.glob("native-*.log")), list(work.glob("receipt-*.json"))
assert len(logs) == len(receipts) == 1
files = {{"native.log": logs[0], "receipt.json": receipts[0]}}
for name in (tf.CHECKPOINT, "results.json.txt"):
    if (work / name).exists():
        files[name] = work / name
assert sum(f.stat().st_size for f in files.values()) < 512000
print("TF_BATCH " + json.dumps({{n:base64.b64encode(f.read_bytes()).decode("ascii") for n,f in files.items()}}), flush=True)
"""
        return decode_batch(self.remote(active, code, seconds + 60))


def idle(meter):
    return meter["count"] == 0 and meter["rate"] == 0 and meter["endpoints"] == []


def release(client, ledger, file, *, now=time.time, sleep=time.sleep, attempts=12):
    active = ledger["active"]
    endpoint = active.get("endpoint")
    last = None
    stop_sent = False
    for attempt in range(attempts):
        if not endpoint:
            try:
                endpoint = client.lookup(active)
                if endpoint:
                    active["endpoint"] = endpoint
                    save(file, ledger)
            except Exception as exc:
                last = str(exc)
                if attempt + 1 < attempts:
                    sleep(6)
                continue
        if endpoint and not stop_sent:
            # Release the known owner even when account-meter or listing reads are down.
            try:
                client.stop(endpoint)
                stop_sent = True
            except Exception as exc:
                last = str(exc)
        try:
            meter = client.meter()
            if endpoint in meter["endpoints"]:
                stop_sent = False
            elif idle(meter) and (endpoint or now() - active["started"] >= 60):
                # A timed-out allocation may register late. Reconcile for a full minute when unknown.
                if endpoint:
                    client.forget(endpoint)
                end = now()
                elapsed = max(0, end - active["started"])
                rate = max(RATE_CEILING, active.get("peak_rate", 0))
                ledger["elapsed_estimate"] += elapsed * rate / 3600
                ledger["metered"] = max(ledger["metered"], ledger["initial_balance"] - meter["balance"])
                active.update(released=end, release_meter=meter)
                ledger["history"].append(active)
                ledger["active"] = None
                save(file, ledger)
                return
            elif endpoint and endpoint not in meter["endpoints"] and meter["endpoints"]:
                client.forget(endpoint)
                raise RuntimeError("our endpoint is gone but account-level zero usage cannot be verified")
            last = "provider still reconciling assignment and usage"
        except Exception as exc:
            last = str(exc)
        if attempt + 1 < attempts:
            sleep(6)
    raise RuntimeError(f"Colab release unconfirmed: {last}. Ledger retained for recovery.")


def allowance(ledger, meter, now):
    active = ledger["active"]
    require(meter["count"] == 1 and meter["endpoints"] == [active["endpoint"]] and
            round(meter["rate"], 2) == 9.59 and 0 < meter["rate"] <= RATE_CEILING, "unexpected active A100 rate or assignment")
    require(active.get("rate", meter["rate"]) == meter["rate"] and
            ledger.get("approved_rate", meter["rate"]) == meter["rate"], "A100 billing rate changed")
    active["rate"] = meter["rate"]
    ledger["approved_rate"] = meter["rate"]
    ledger["metered"] = max(ledger["metered"], ledger["initial_balance"] - meter["balance"])
    left = min(LIMIT - ledger["metered"], meter["balance"]) * 3600 / RATE_CEILING
    return math.floor(min(active["deadline"]-now, left) - RELEASE_RESERVE - OVERHEAD - 5)


def run(client, root, initial=None, factor=live_factor, now=time.time, sleep=time.sleep):
    root.mkdir(mode=0o700, parents=True, exist_ok=True)
    path = root / "budget.json"
    with (root / "writer.lock").open("a") as fp:
        fcntl.flock(fp, fcntl.LOCK_EX | fcntl.LOCK_NB)
        ledger = json.loads(path.read_text()) if path.exists() else None
        require(ledger is None or ledger["limit"] == LIMIT, "unknown existing budget ledger")
        if ledger and ledger["active"]:
            release(client, ledger, path, now=now, sleep=sleep)
        prior = replay(root, seed() if initial is None else initial)
        if prior.terminal or factor():
            return prior
        meter = client.meter()
        require(idle(meter), "account must be idle before allocating")
        if ledger is None:
            require(not any(root.glob("batch-*")), "missing previous budget ledger")
            ledger = {"limit": LIMIT, "initial_balance": meter["balance"], "metered": 0, "elapsed_estimate": 0,
                      "active": None, "history": []}
        ledger["metered"] = max(ledger["metered"], ledger["initial_balance"] - meter["balance"])
        remaining = LIMIT - max(ledger["elapsed_estimate"], ledger["metered"])
        require(meter["balance"] >= remaining, "insufficient compute-unit balance")
        seconds_left = remaining * 3600 / RATE_CEILING
        require(seconds_left > RELEASE_RESERVE + OVERHEAD + 120, "remaining budget too small to provision")
        started = now()
        active = {"notebook": str(uuid.uuid4()), "started": started, "deadline": started + seconds_left,
                  "initial_meter": meter}
        ledger["active"] = active
        save(path, ledger)
        try:
            active["endpoint"] = client.create(active)
            save(path, ledger)
            # Inspect pricing before GPU work. The remote cutoff is armed on this same assignment.
            def refresh():
                current = client.meter()
                active["peak_rate"] = max(active.get("peak_rate", 0), current["rate"])
                active["last_meter"] = current
                save(path, ledger)
                result = allowance(ledger, current, now())
                save(path, ledger)
                return result
            refresh()
            client.arm(active)
            while not prior.terminal and not factor():
                seconds = min(SLICE_TIME, refresh())
                if seconds < 20:
                    break
                files = client.batch(active, prior, seconds)
                prior = commit(root, prior, files)
                print(f"Validated {prior.count}/960 classes; factors {prior.factors}", flush=True)
                refresh()
        finally:
            release(client, ledger, path, now=now, sleep=sleep)
        return prior


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--authorize-cu", required=True, choices=["33"])
    parser.parse_args()
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, lambda *_: sys.exit(128))
    print(run(Colab(), BAND_DIR))


if __name__ == "__main__":
    main()
