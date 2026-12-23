#!/bin/zsh
emulate -LR zsh
set -euo pipefail
umask 077

project_dir=${0:A:h}
state_dir="$HOME/Library/Application Support/eff-prime-search"
previous="$state_dir/mfakto-78"
driver="$state_dir/mfakto-chain"
label=local.eff-prime.tf344700023.through80
domain="gui/$(/usr/bin/id -u)"
service="$HOME/Library/LaunchAgents/$label.plist"

cd "$previous"
/usr/bin/shasum -a 256 --check --status <<'SHA'
c996a877b9fa6ea4feb139223f9ebe2d70df8bec680580419eed147eeba20003  mfakto
5cffb1dbdbd99a6c4b5f86c4263a4f7df8fb9cb112811620c8349f72e7cbef67  mfakto.ini
710ce33b0799ca805824e4c6aecb2afe44a9b80090f2efef93b63c90ddbf13ab  followup.py
SHA
for high in 79 80; do
  stage="$state_dir/mfakto-$high"
  if [[ ! -d "$stage" ]]; then
    pending=$(/usr/bin/mktemp -d "$state_dir/.mfakto-$high.XXXXXXXX")
    /bin/cp -p mfakto mfakto.ini COPYING *.cl tf_debug.h "$pending/"
    print -r -- "Factor=344700023,$((high-1)),$high" > "$pending/worktodo.txt"
    /bin/mv "$pending" "$stage"
  fi
  for item in mfakto mfakto.ini *.cl tf_debug.h; do
    /usr/bin/cmp "$item" "$stage/$item"
  done
done
/bin/mkdir -p "$driver"
for item in tf_chain.py tf_chain.zsh; do
  /usr/bin/install -m 700 "$project_dir/$item" "$driver/$item"
done
/usr/bin/install -m 600 followup.py "$driver/followup.py"

/usr/bin/python3 - "$service" "$label" "$driver" <<'PY'
from pathlib import Path
import os, plistlib, sys, tempfile
target, label, directory = sys.argv[1:]
folder = Path(directory)
config = {"Label": label, "ProgramArguments": ["/bin/zsh", str(folder/"tf_chain.zsh")],
          "WorkingDirectory": directory, "Nice": 5, "RunAtLoad": True,
          "KeepAlive": {"SuccessfulExit": False}, "ThrottleInterval": 300,
          "ExitTimeOut": 600, "StandardOutPath": str(folder/"gate.log"),
          "StandardErrorPath": str(folder/"gate.err")}
payload = plistlib.dumps(config)
path = Path(target)
if path.exists() and plistlib.loads(path.read_bytes()) != config:
    raise SystemExit(f"Unexpected existing service at {target}")
if not path.exists():
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as out:
        out.write(payload)
    os.replace(out.name, path)
PY
/usr/bin/plutil -lint "$service"
if ! /bin/launchctl print "$domain/$label" >/dev/null 2>&1; then
  /bin/launchctl bootstrap "$domain" "$service"
fi
/bin/launchctl print "$domain/$label" | /usr/bin/awk '/^[[:space:]]*(state|pid) = / {print}'
