#!/bin/zsh
# Run one bounded stock CLI continuation with an independent factoring-resume watchdog.
set -eu
exec /opt/homebrew/bin/python3 - "$@" <<'PY'
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import struct
import subprocess
import sys
import time
import zlib

binary, work, min_step = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), int(sys.argv[3])
label = "gui/501/local.eff-prime.tf344700023"
factor_path = str(Path.home() / "Library/Application Support/eff-prime-search/mfakto-77/mfakto")
def factor_pid():
    info = subprocess.check_output(["/bin/launchctl", "print", label], text=True)
    if "program = " + factor_path + "\n" not in info:
        raise RuntimeError("unexpected factoring executable")
    m = re.search(r"^\s*pid = (\d+)$", info, re.M)
    if not m:
        raise RuntimeError("factoring worker absent")
    return int(m[1])

def native():
    name = work / "llunsafe_m_344700023.ckpt"
    with name.open("rb") as inp:
        header = inp.read(28)
    ver, exp, mode, backend, step, elapsed = struct.unpack("<IIIIId", header)
    if (ver, exp, mode, backend) != (2, 344700023, 2, 1):
        raise RuntimeError(f"unexpected native checkpoint header {header.hex()}")
    return name, step, elapsed

def audit(path):
    n = path.stat().st_size
    if n != 1342177312:
        raise ValueError(f"unexpected checkpoint size {n}")
    sha, crc, left = hashlib.sha256(), 0, n - 4
    with path.open("rb") as inp:
        while left:
            b = inp.read(min(left, 4 * 1024**2))
            if not b:
                raise ValueError("truncated checkpoint")
            sha.update(b)
            crc = zlib.crc32(b, crc)
            left -= len(b)
        trailer = inp.read(4)
    if struct.unpack("<I", trailer)[0] != ((~crc & 0xffffffff) ^ 0xa23777ac):
        raise ValueError("checkpoint CRC mismatch")
    sha.update(trailer)
    return sha.hexdigest()

name, start, start_elapsed = native()
if start >= min_step:
    raise ValueError("target has already been reached")
initial_sha = audit(name)
stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
out = work / ("stock-" + stamp + ".log")
guardlog = work / ("guard-" + stamp + ".log")
pid = factor_pid()
watchdog_code = """
import os,re,signal,subprocess,sys,time
pid=int(sys.argv[1]);time.sleep(300)
info=subprocess.check_output(['/bin/launchctl','print',sys.argv[2]],text=True)
if 'program = '+sys.argv[3]+'\\n' in info and re.search(r'^\\s*pid = '+str(pid)+r'$',info,re.M):
 os.kill(pid, signal.SIGCONT);print('watchdog sent SIGCONT',pid,flush=True)
"""
guard = subprocess.Popen([sys.executable, "-c", watchdog_code, str(pid), label, factor_path],
                         stdin=subprocess.DEVNULL, stdout=guardlog.open("xb"), stderr=subprocess.STDOUT,
                         start_new_session=True)
child = None
sig_elapsed = None
paused = False
worker_resumed = False
started = time.monotonic()
try:
    if factor_pid() != pid:
        raise RuntimeError("factoring worker identity changed")
    os.kill(pid, signal.SIGSTOP)
    paused = True
    time.sleep(0.3)
    state = subprocess.check_output(["/bin/ps", "-o", "stat=", "-p", str(pid)], text=True).strip()
    if "T" not in state:
        raise RuntimeError(f"factoring worker still active: {state}")
    print("factoring paused", pid, "initial LL checkpoint", start, "sha256", initial_sha, flush=True)
    policy = '(version 1)(allow default)(deny network*)(deny file-write*)(allow file-write* (subpath ' + json.dumps(str(work)) + ')(literal "/dev/null")(literal "/dev/tty"))'
    cmd = ["/usr/bin/sandbox-exec", "-p", policy, str(binary), "344700023", "-llunsafe",
           "-engine-marin", "-d", "0", "-f", str(work), "-t", "45"]
    with out.open("xb") as log:
        child = subprocess.Popen(cmd, cwd=work, stdin=subprocess.DEVNULL, stdout=log,
                                 stderr=subprocess.STDOUT, start_new_session=True,
                                 env={"PATH":"/usr/bin:/bin", "TMPDIR":str(work), "LC_ALL":"C"})
        deadline = started + 275
        while child.poll() is None:
            age = time.monotonic() - started
            try:
                current = native()[1]
            except FileNotFoundError:
                current = 0  # brief window between the two checkpoint renames
            if sig_elapsed is None and (current >= min_step or age > 215):
                # The native signal handler finishes its current work and writes a checkpoint.
                os.kill(child.pid, signal.SIGINT)
                sig_elapsed = age
                print("sent SIGINT", "last atomically published step", current, "wall", age, flush=True)
            if time.monotonic() >= deadline:
                raise TimeoutError("stock client exceeded its controlled window")
            time.sleep(0.3)
finally:
    if paused:
        if factor_pid() == pid:
            os.kill(pid, signal.SIGCONT)
            worker_resumed = True
            print("factoring resumed", pid, "wall", time.monotonic() - started, flush=True)
    if worker_resumed or not paused:
        guard.terminate()
        guard.wait()
    if child is not None and child.poll() is None:
        os.killpg(child.pid, signal.SIGKILL)
        child.wait()
wall = time.monotonic() - started
final, last, final_elapsed = native()
log = out.read_text(errors="replace")
if (child.returncode not in (0, 1) or sig_elapsed is None or last < min_step or
        "Resuming from a checkpoint." not in log or "Interrupted by user, state saved at iteration" not in log):
    raise RuntimeError(f"unexpected stock continuation result, exit={child.returncode} step={last}, log={out}")
final_sha = audit(final)
old = Path(str(final) + ".old")
record = {"stock_executable": str(binary), "start_step": start, "end_step": last,
          "start_native_sha256": initial_sha, "end_native_sha256": final_sha,
          "old_native_sha256": audit(old), "stock_exit": child.returncode, "stock_log": str(out),
          "paused_factor_pid": pid, "factor_resumed": worker_resumed, "sigint_after_seconds": sig_elapsed,
          "whole_pause_seconds": wall, "native_elapsed_delta_seconds": final_elapsed - start_elapsed}
out.with_suffix(".json").write_text(json.dumps(record, indent=2) + "\n")
print(json.dumps(record), flush=True)
PY
