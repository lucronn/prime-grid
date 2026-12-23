#!/bin/zsh
# Installed in mfakto-78. The current band can finish before the screened PRP starts.
set -eu
umask 077
cd "${0:A:h}"
service="$HOME/Library/LaunchAgents/local.eff-prime.prp332268407.plist"
while [[ -f "$service" && ! -f ../prp-332268407/gpu-released.json ]]; do
  /bin/sleep 30
done
exec /usr/bin/python3 -B ./followup.py
