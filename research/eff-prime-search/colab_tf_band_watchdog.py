"""Detached provider-side unassignment deadline for one Colab runtime."""

import json
import os
from pathlib import Path
import sys
import time
import urllib.request


def supervise(directory, deadline, clock=time.time, monotonic=time.monotonic, sleep=time.sleep, request=None):
    addr = os.environ["TBE_RUNTIME_ADDR"]
    if not addr or any(char in addr for char in "/?#@"):
        raise ValueError("invalid runtime management address")
    cutoff = monotonic() + max(0, deadline - clock())
    if request is None:
        def request():
            req = urllib.request.Request(f"http://{addr}/unassign", data=b"", method="POST")
            with urllib.request.urlopen(req, timeout=5) as response:
                return response.status
    directory = Path(directory)
    (directory / "armed").write_text(str(os.getpid()))
    while True:
        try:
            lease = float((directory / "lease").read_text())
        except (OSError, ValueError):
            break
        left = min(cutoff - monotonic(), deadline - clock(), lease - clock())
        if left <= 0:
            break
        sleep(min(left, 2))
    while True:
        try:
            status = request()
            print(json.dumps({"unassign_http": status}), flush=True)
        except Exception as error:
            print(type(error).__name__, flush=True)
        # A successful request normally tears the runtime down. Retry if it survives.
        sleep(5)


if __name__ == "__main__":
    supervise(sys.argv[1], float(sys.argv[2]))
