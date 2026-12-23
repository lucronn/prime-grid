#!/bin/zsh
# Register only the independent observer. The GPU handoff and its worker are separate jobs.
set -eu
repo=${0:A:h}
state="$HOME/Library/Application Support/eff-prime-search/ll-jacobi-monitor"
label=local.eff-prime.ll344700023.jacobi
plist="$HOME/Library/LaunchAgents/$label.plist"
/usr/bin/install -d -m 700 "$state"
/usr/bin/install -m 600 "$repo/ll_jacobi_monitor.py" "$state/ll_jacobi_monitor.py.next"
/usr/bin/install -m 700 "$repo/ll_jacobi_monitor.zsh" "$state/ll_jacobi_monitor.zsh.next"
/bin/mv -f "$state/ll_jacobi_monitor.py.next" "$state/ll_jacobi_monitor.py"
/bin/mv -f "$state/ll_jacobi_monitor.zsh.next" "$state/ll_jacobi_monitor.zsh"
configuration=$(/opt/homebrew/bin/python3.13 -B - "$label" "$state" "$plist" <<'PY'
import os
from pathlib import Path
import plistlib, sys, tempfile
label, state, dest = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
job = {"Label": label, "ProgramArguments": ["/bin/zsh", str(state / "ll_jacobi_monitor.zsh")],
       "RunAtLoad": True, "StartInterval": 120, "Nice": 15,
       "LowPriorityIO": True, "WorkingDirectory": str(state),
       "StandardOutPath": str(state / "observer.log"), "StandardErrorPath": str(state / "observer.err")}
if dest.exists() and plistlib.loads(dest.read_bytes()) == job:
    print("same")
    sys.exit(0)
with tempfile.NamedTemporaryFile(dir=dest.parent, delete=False) as f:
    plistlib.dump(job, f)
    f.flush()
    os.fsync(f.fileno())
os.replace(f.name, dest)
print("changed")
PY
)
/usr/bin/plutil -lint "$plist"
domain="gui/$(/usr/bin/id -u)"
if /bin/launchctl print "$domain/$label" >/dev/null 2>&1; then
    [[ "$configuration" == changed ]] || exit 0
    /bin/launchctl bootout "$domain/$label"
fi
/bin/launchctl bootstrap "$domain" "$plist"
